# Can quakes from other catalogued sources produce this match?

We scored every catalogue start on the same 18 selected days with two earlier A1 references, one from February and one from June. For each event we kept the weaker reference match, requiring the two stations to agree within two seconds. We fixed a coverage rule before inspecting the competing events. At least 90% of the 13-minute search around each start had to be scoreable with both references. [Test protocol](protocol.md)

| Catalogue group | Eligible / examined | Highest eligible score |
| --- | ---: | ---: |
| A1 | 10 / 11 | 0.779 |
| Another numbered deep source | 69 / 79 | 0.178 |
| Other catalogue label | 9 / 12 | 0.190 |
| Unclassified or suspected | 35 / 39 | 0.094 |

The two references gave March 23 a weaker score of 0.336 in the available data, with peaks 0.30 seconds apart. Its five-minute signal window was nearly complete, but gaps elsewhere reduced usable coverage over the 13-minute search to **58.6%**. We therefore excluded the candidate under the original rule. The other sources provide a descriptive comparison only. The sample cannot supply a formal source assignment or false-match rate for March 23. These two single-reference comparisons use a different detector from the five-event stack.

Run `python source-test/compare_sources.py` from the release root after `python stack/fetch.py`. It writes all individual measurements and the summary. [Event-level results](event_scores.csv) · [Summary](summary.json)
