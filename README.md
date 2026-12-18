# MyGit

Personal sandbox repository for coding practice, systems experiments, reinforcement learning, and miscellaneous side projects.

## Repository Structure

| Path | Description |
| --- | --- |
| `practice/` | Coding & systems-design practice in C++, Python, and Verilog (in-memory DB, transactional & time-based KV stores, resumable iterators, spreadsheet engine, GPU credit tracker, web crawler, job scheduling, LRU cache, Unix `cd`, 5-stage pipelined RISC CPU). |
| `infra/` | One-shot infrastructure and storage prototypes: `hdfs-cpp` (C++), `leveldb-go` (Go), `minidb` & `mindb-codex` (Python SQL databases). |
| `rl/` | Reinforcement learning experiments — MDP gridworld pathfinding, Tic-Tac-Toe, and Gymnasium environments (`CartPole`, `Pendulum`, `Acrobot`, `MountainCar`, `LunarLander`, `CarRacing`) using DQN, PPO, REINFORCE, and SAC. |
| `nn/` | Neural network and PyTorch tutorial notebooks (`nn_tutorial.ipynb`, `torch_learn.ipynb`). |
| `nba50pt_notif/` | Python script that checks recent NBA box scores for 50+ point performances and sends macOS desktop notifications. |
| `algorithm/` | Standalone C++ algorithm exercises (`LRU.cc`, `codinglibrary.cpp`, `nqueen.cpp`, `some_sample.cc`, `twentyfour.cpp`, `wordLadder2.cpp`). |
| [`twitter_bot_filter_chrome_extension/`](twitter_bot_filter_chrome_extension/) | Chrome extension that marks likely LLM-bot replies on X using a local E5 cross-encoder (ONNX/WASM). Replies only; no data leaves the browser. |

## Quick Usage

### C++ Practice (`practice/`)

Compiled executables in `practice/` are ignored via `.gitignore`. Build and run any file with a C++17+ compiler:

```bash
cd practice
g++ -std=c++17 -O2 inmemdb.cc -o inmemdb && ./inmemdb
```

### Reinforcement Learning (`rl/`)

Requires Python 3.8+ (standard library only for the basic MDP scripts; PyTorch / Gymnasium for the environment experiments):

```bash
cd rl
python3 mdp_board_pathfinding.py
python3 mdp_board_pathfinding_q_function.py
```

### Twitter Bot Filter Chrome extension (`twitter_bot_filter_chrome_extension/`)

A local Chrome MV3 extension that marks likely LLM-bot replies on X. It needs a
model download once, then is loaded unpacked with no build step:

```bash
cd twitter_bot_filter_chrome_extension
bash scripts/fetch-model.sh
# chrome://extensions -> Developer mode -> Load unpacked -> select this folder
```

See [`twitter_bot_filter_chrome_extension/README.md`](twitter_bot_filter_chrome_extension/README.md)
for setup, model details, evaluation results, and retraining instructions.
