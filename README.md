# Railweave

**Practice score** 55.1 · All five cities passed all three service tests.

**Recipe** Connect the population peaks with a minimum spanning tree, add shortcuts and backup routes, then swap links while bounding detour and exposure to single breaks. Bend these corridors toward unserved blocks and add short branches that stop as soon as their target blocks are within walking distance.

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
| Berlin | 36.8 | 339.5 | 65.71% | 1.3518 | 2.29% |
| Madrid | 56.3 | 400.3 | 74.92% | 1.3831 | 1.09% |
| Seoul | 49.2 | 541.7 | 75.43% | 1.3790 | 0.41% |
| Vienna | 53.9 | 328.1 | 69.03% | 1.4582 | 15.43% |
| Warsaw | 79.4 | 334.5 | 59.26% | 1.4114 | 16.75% |

A separate controlled replay with straight corridors required 563.0 km in Seoul. Allowing gentle bends before adding branches reduced that to 541.7 km with the same coverage target.

Each city score is the ratio of designed to real track length multiplied by 100 after meeting the service tests. The mean uses equal weights across cities. Two local runs produced byte-identical networks, including an isolated replay on stripped inputs. The official final uses unseen cities.

AI-assisted implementation. Practice data in the kit comes from WorldPop 2020 (CC BY 4.0) and © OpenStreetMap contributors (ODbL).
