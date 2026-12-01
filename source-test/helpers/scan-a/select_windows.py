"""Choose windows using only Apollo 12 scores and the historical event catalogue."""
import csv
import datetime as dt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def iso(text):
    return dt.datetime.fromisoformat(text.replace("Z", "+00:00"))


def select():
    station12 = read(ROOT / "forward_detections_1971_ge_theta.csv")
    catalogue = read(ROOT.parent / "catalogs/sources/levent.1008weber.csv")
    year = dt.datetime(1971, 1, 1, tzinfo=dt.timezone.utc)
    events = []
    for row in catalogue:
        if row["Y"].strip() != "71" or not row["S"].strip().isdigit():
            continue
        hour, minute = divmod(int(row["S"]), 100)
        events.append(year + dt.timedelta(days=int(row["JD"])-1, hours=hour, minutes=minute))

    selected = []
    # Reference and independent positive controls are known A1 events. Anchor all
    # windows at the S12 matched-filter peak, keeping the inter-station delay.
    known = {"1971-02-22T15:53": "reference", "1971-03-23T21:15": "positive",
             "1971-05-17T05:36": "positive", "1971-06-09T10:17": "positive",
             "1971-09-02T23:14": "positive", "1971-06-12T06:39": "positive"}
    others = []
    for alert in station12:
        time = iso(alert["window_start_utc"])
        kind = known.get(alert["window_start_utc"][:16])
        near = min(abs((event-time).total_seconds()) for event in events)
        row = dict(kind=kind or "search", utc=alert["window_start_utc"],
                   s12_score=float(alert["D"]), nearest_start_s=round(near, 1))
        if kind:
            selected.append(row)
        elif time.month >= 3 and 2 <= time.hour < 22 and near > 3600:
            others.append(row)
    return selected + sorted(others, key=lambda row: -row["s12_score"])[:20]


if __name__ == "__main__":
    rows = select()
    with (ROOT / "windows.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
