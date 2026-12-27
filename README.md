# Slime-mould railway entry (TSK-SKT97R2S)

Official kit score, run Sun Dec 27, 2026 with `python score.py --run entry.py`:

| City | Score | Beaten |
|---|---:|---|
| Berlin | 52.2 | yes |
| Madrid | 65.2 | yes |
| Seoul | 61.3 | yes |
| Vienna | 73.7 | yes |
| Warsaw | 127.9 | yes |
| Average | 76.1 | 5 of 5 |

Slime mould baseline is 129.5. Organizer's own best recipe is 55.6. Lowest wins.

`entry.py` is deterministic. Two runs on the stripped Seoul input produced identical network files (sha256 bb09f1cb5146d8d5c88c062a357c63eac0ae6a2b80e27f2762c8c099946d7cf3).

Public repo: https://github.com/laund71/slime-mould-railway
The fixed commit is the published `main` HEAD of this repository. `entry.py` is at the top level.

## Submission text

76.1
The recipe builds a 2-edge-connected backbone on the population peaks from a minimum spanning tree plus a minimum-weight matching of its odd-degree vertices, then adds peak-to-peak chords until the mean peak-pair detour is at most 1.36 and prunes redundant long backbone edges. It then adds short spurs from that backbone to uncovered population until about 76.5% of people live within 1 km of track.
Pruning redundant long backbone edges after the detour chords, which cut Warsaw's backbone from about 450 km to 395 km and also shortened Berlin, Madrid, and Seoul.
It will fail on a hidden city whose real railway covers well above 76% of people, or whose counted peaks need a detour below about 1.40, because the fixed coverage and detour margins are set from the five practice cities. Warsaw is already the weak practice city at 127.9 because its real railway is short and covers only about 51% of people, so the peak backbone itself is long relative to that railway.
