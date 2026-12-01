"""Score known lunar events of competing source families at both stations."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
helpers = HERE / "helpers" / "network-test"
if not helpers.is_dir():
    helpers = HERE.parents[1] / "network-test"
sys.path.insert(0, str(helpers))
import search as network


def category(kind):
    if kind == "A1":
        return "A1"
    if kind.startswith("A") and kind[1:].isdigit() and int(kind[1:]) > 0:
        return "other numbered deep source"
    if not kind or kind in {"A", "A0", "X", "M"}:
        return "unclassified or suspected"
    return "other catalogue label"


def intervals_for_day(day, catalog):
    midnight = network.mid(day)
    rows = []
    for begin, _, kind in catalog:
        if begin.date() != midnight.date():
            continue
        conflict = any(begin.timestamp()-180 < s.timestamp()+300 and
                       begin.timestamp()+900 > b.timestamp()-300
                       for b, s, source in catalog if source=="A1")
        rows.append(dict(utc=begin.isoformat(), label=kind, category=category(kind),
                         a1_overlap=kind!="A1" and conflict,
                         anchor=(begin-midnight).total_seconds()))
    if day == 82:
        rows.append(dict(utc="1971-03-23T12:44:20.226+00:00", label="candidate",
                         category="candidate", a1_overlap=False, anchor=12*3600+44*60+20.226))
    return rows


def summarize(records):
    candidate = next(r for r in records if r["category"]=="candidate")
    observed = min(candidate[ref] for ref in network.TEMPLATES)
    groups = {}
    for name in sorted({r["category"] for r in records} - {"candidate"}):
        available = [r for r in records if r["category"]==name]
        eligible = [r for r in available if r["included"]]
        strongest = max(eligible, key=lambda r:r["score"], default=None)
        groups[name] = dict(catalogued=len(available), included=len(eligible),
                            descriptively_at_or_above_observed=sum(r["score"]>=observed for r in eligible),
                            peak=strongest, distinct_labels=sorted({r["label"] for r in eligible}))
    return {"candidate":candidate, "observed_during_available_time":observed, "control_groups":groups}


def main():
    # The distribution shares the stack reconstruction's hash-verified NASA files.
    stack_directory = HERE.parent / "stack"
    if (stack_directory / "raw" / "levent.1008weber.csv").is_file():
        network.DATA = stack_directory / "raw"
        network.ARCH = network.DATA / "levent.1008weber.csv"
        network.wave.ROOT = stack_directory
    references = network.templates()
    catalog = network.pds_intervals()
    all_records = []
    for day in network.DAYS:
        rows = intervals_for_day(day,catalog)
        station_scores = {}
        clocks = {}
        for site in ("s12","s14"):
            data = [network.wave.series(f"{day:03}", channel, site) for channel in network.CH]
            for reference in network.TEMPLATES:
                template = references[reference,site]["waves"]
                station_scores[reference,site] = np.mean(
                    [network.wave.correlation(x,t) for x,t in zip(data,template)],axis=0)
            n = len(station_scores[reference,site])
            clocks[site] = network.warp(np.arange(n)/network.FS, network.att(day,site))
        for reference in network.TEMPLATES:
            time = {s:clocks[s]-references[reference,s]["corr_s"] for s in clocks}
            s14,_ = network.aligned_s14(time["s12"],time["s14"],station_scores[reference,"s14"],
                                        np.isfinite(clocks["s14"]))
            joint = np.minimum(station_scores[reference,"s12"],s14)
            joint[~np.isfinite(clocks["s12"])] = np.nan
            for r in rows:
                first = round((r["anchor"]-180)*network.FS)
                last = round((r["anchor"]+600)*network.FS)
                a, b = max(0,first), min(n,last)
                values = joint[a:b]
                ok = np.isfinite(values)
                r[reference+"_coverage"] = round(int(ok.sum())/(last-first),6)
                r[reference] = r[reference+"_offset_s"] = None
                if ok.any():
                    i = int(np.argmax(np.where(ok,values,-np.inf)))
                    r[reference]=float(values[i])
                    r[reference+"_offset_s"]=round((i+a)/network.FS-r["anchor"],3)
        for r in rows:
            del r["anchor"]
            r["included"] = min(r[ref+"_coverage"] for ref in network.TEMPLATES)>=.9 and not r["a1_overlap"]
            r["score"] = min(r[ref] for ref in network.TEMPLATES) if r["included"] else None
            r["peak_separation_s"] = (round(abs(r["February_offset_s"]-r["June_offset_s"]),3)
                                      if r["score"] is not None else None)
            all_records.append(r)
    with (HERE/"event_scores.csv").open("w",newline="") as output:
        writer=csv.DictWriter(output,fieldnames=list(all_records[0]))
        writer.writeheader()
        writer.writerows(all_records)
    result=summarize(all_records)
    (HERE/"summary.json").write_text(json.dumps(result, indent=2,allow_nan=False)+"\n")
    print(result["candidate"])
    for name,group in result["control_groups"].items():
        print(name,group["descriptively_at_or_above_observed"],group["included"],
              "distinct labels",len(group["distinct_labels"]))


if __name__=="__main__":
    main()
