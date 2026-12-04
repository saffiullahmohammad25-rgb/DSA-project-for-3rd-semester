# Outbreak Lab - Disease Spread Simulator and Contact Tracing System

Data Structures and Algorithms, 3rd semester end-semester project.
C++ backend + Python visualiser + interactive web front end. Nothing is hard-coded: network size, contacts,
transmission chance, vaccine efficacy, patient zero, who is protected, and strategy parameters are all inputs.

## Visual Studio (Windows)
Open the folder in Visual Studio (File > Open > Folder), press Ctrl+Shift+B to build, then run `py -3 server.py`. Step-by-step instructions are in **VISUAL_STUDIO.md**.

## Quick start (one command, opens in your browser)
```
python server.py          # or double-click run.bat on Windows, or press Run in VS Code
```
The browser opens at http://127.0.0.1:8000. The first run compiles the C++ backend automatically (needs `g++`).
Play, Next day and Compare strategies are computed by the C++ backend; the header shows "C++ backend connected".
If the backend cannot be built, the page still works in browser-only mode. No pip installs are needed for the app.
(`visualize.py` is an optional extra for saving pictures and GIFs and needs `pip install networkx matplotlib`.)

## Build and run (command line)
```
make            # builds ./outbreak
make test       # runs unit tests on hand-made graphs with known answers
./outbreak      # interactive menu
```
Batch mode (flags override values read from a file):
```
./outbreak --gen 120 4 --seed 7 --p 0.6 --zero 5 --run --compare 8 300 --export result.json --save net.txt
./outbreak --file data/sample_network.txt --zero 3 --compare 5 500
./outbreak --file net.txt --menu          # load, then open the menu
./outbreak --help
```
Visualise (needs `pip install networkx matplotlib`):
```
python tools/visualize.py result.json                      # window
python tools/visualize.py result.json --out outbreak.png
python tools/visualize.py result.json --animate outbreak.gif
```

## Presenting the app
- **Presentation mode** (button or `P`) hides the side panels and enlarges the network, so the whole outbreak fits on a projector.
- Keyboard: `Space` play/pause, `→` next day, `R` reset, `1`-`4` choose the click action (patient zero, trace, quarantine, vaccinate), `T` light/dark theme.
- The **BFS queue** strip shows the people infected today, the queue the algorithm is working through. Red lines show who infected whom.
- The header says **C++ backend connected** when started through `server.py`. Without the backend (for example, opening `frontend/index.html` directly) the same app runs in the browser with the same rules.
- Vaccine efficacy and the transmission chance are sliders, and both the browser and the C++ backend use them the same way.

## Menu
1 generate random network - 2 load file - 3 set transmission / vaccine efficacy - 4 choose patient zero - 5 run simulation -
6 contact tracing (any depth) - 7 super-spreader ranking - 8 quarantine / vaccinate (by ID, top-K, risk priority, random) -
9 compare strategies - 10 clusters - 11 save network - 12 export result JSON - 13 summary. Every input is validated.

## Using the backend and the web front end together
Both read and write the same plain-text network format:
```
# comment
N 120            create people 0..119          I 5 9 12     people with these IDs (isolated ones too)
E 3 7  (or 3 7)  a contact                     P 0.6        transmission chance
F 1.0            vaccine efficacy              Z 4          patient zero
Q 1 2            quarantined                   V 8 9        vaccinated
```
- Front end -> backend: press **Export to text** in Outbreak Lab, paste into `net.txt`, run `./outbreak --file net.txt --menu`.
- Backend -> front end: `./outbreak --save net.txt` then **Import file** in the front end.
- Backend run -> front end replay: `--export result.json`, then **Import file** with the JSON. The front end redraws the same
  network and replays your C++ outbreak day by day.

## Where each data structure is used
| Concept | Where |
|---|---|
| Graph (adjacency list) | `Graph::adj_` in `src/Graph.hpp` |
| Hash map | `Graph::index_` maps person ID to internal index |
| BFS + queue | `Simulator::run` (one level = one day), `Graph::trace`, `Graph::distances` |
| DFS | `Graph::components` (clusters, optionally ignoring protected people) |
| Sorting | `Graph::rankByDegree` (super-spreaders) |
| Priority queue | `pickByRisk`: risk = contacts / (1 + distance from patient zero) |
| Monte Carlo | `Simulator::monteCarlo`, `compareStrategies` |

Complexity: one outbreak is O(V + E). Contact tracing is O(V + E). Ranking is O(V log V). Strategy comparison is O(R x (V + E)) for R runs.

## Modelling notes
- A person is infectious for one day (their BFS level), infects each healthy contact with probability P, then recovers.
- Quarantined people neither catch nor pass on the disease (equivalent to removing their edges). Vaccinated people are infected with chance P x (1 - efficacy); efficacy 1 means fully immune.
- Peak day ignores day 0 (patient zero).

## Testing plan (implemented in tests/test_core.cpp)
Hand-made path, star and cluster graphs with known BFS levels, quarantine and vaccine behaviour, trace depth, DFS cluster count,
hash lookups with non-contiguous IDs, duplicate/self-contact handling, file round trip and bad-input errors, and a statistical check that
protecting hubs beats doing nothing on a generated network.

## Layout
```
server.py  run.bat  Makefile  CMakeLists.txt  README.md  VISUAL_STUDIO.md  (entry points: start here)
backend/src/   Graph.hpp  Simulator.hpp  IO.hpp  main.cpp     (C++ backend; `--api` mode is used by server.py)
backend/tests/ test_core.cpp                                  (unit tests, `make test`)
frontend/      index.html                                     (the web app)
tools/         visualize.py                                   (optional plots and GIFs)
data/          sample_network.txt  sample_result.json         (example inputs and outputs)
```
