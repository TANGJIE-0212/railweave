# Railweave

**Practice score** 54.6 · All five cities passed all three service tests.

**Recipe** Connect population peaks with a spanning tree, then add and swap shortcuts that also protect against single breaks. Bend corridors toward unserved blocks, add short feeders and move junctions inward only if covered cells stay served and no through trip gets longer.

**Biggest saving** Let shortcuts do double duty as backup routes before adding links solely for resilience. Together with a tighter link budget and adjusted corridors this brought Warsaw from 477.2 to 392.2 km in development.

**Likely failure** A compact city with an unusually dense existing rail system can exceed the estimated coverage target. A particularly direct subset of stations can also beat the network's average detour.

## Replay

Run with Python 3.12 and the [practice kit at 867823f](https://github.com/LordSecretive/beat-the-slime-mould/tree/867823f0b931eba8429a84e243f0974560872afa). From a checkout of the kit, with this repository in a sibling directory, run

```sh
python -m pip install -r requirements.txt
python score.py --run ../railweave/entry.py
```

For a single instance, run `python entry.py city.json network.json`. The input contains only `people` and `peaks`. Population size and concentration set the service targets. The search uses fixed iteration limits and reads no other datasets.

| Practice city | Score ↓ | Track (km) | People within 1 km | Mean detour | Cut-off share |
|---|---:|---:|---:|---:|---:|
| Berlin | 36.4 | 335.8 | 65.72% | 1.3396 | 2.31% |
| Madrid | 55.7 | 395.5 | 75.00% | 1.3742 | 1.10% |
| Seoul | 48.5 | 533.8 | 75.44% | 1.3703 | 0.41% |
| Vienna | 53.5 | 325.9 | 69.15% | 1.4494 | 15.48% |
| Warsaw | 78.9 | 332.1 | 59.36% | 1.3975 | 16.79% |

The junction pass reduced total track by 21.0 km versus the previous entry (55.1). Across the five practice cities it retained all previously served population cells and reached 38 more. No shortest path between any two peaks increased. Cut-off shares increased slightly in four cities as total track shrank, and stayed below the real systems in all five.

Each city score is the ratio of designed to real track length multiplied by 100 after meeting the service tests. The mean uses equal weights across cities. Two local runs produced byte-identical networks, including an isolated replay on stripped inputs. The official final uses unseen cities.

AI-assisted implementation. Practice data in the kit comes from WorldPop 2020 (CC BY 4.0) and © OpenStreetMap contributors (ODbL).
