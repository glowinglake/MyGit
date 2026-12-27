"""
Minimal, Low-Memory DQN for Atari Freeway (ALE/Freeway-v5).

Freeway is a classic Atari 2600 game where a chicken crosses a 10-lane highway:
- Actions: Discrete(3) -> 0: NOOP, 1: UP, 2: DOWN
- Reward:  +1 each time the chicken reaches the top of the screen, 0 otherwise
- Episode: ~2,048 steps (~2m16s of game time at 60Hz with frame_skip=4)

Design goals (readability, learning, low memory):
- Single-file, minimal PyTorch DQN (Nature CNN + optional Double DQN toggle)
- Single-frame uint8 ring buffer: stores each 84x84 grayscale frame ONCE as uint8
  (~7 KB/frame) and reconstructs 4-frame stacks on the fly when sampling.
  50,000 steps uses ~353 MB RAM instead of >11 GB for naive float32 (s, s') stacks.
- All hyperparameters live in `Config` at the top for easy tweaking.

Dependencies:
  pip install torch numpy gymnasium "ale-py>=0.9" opencv-python

Run:
  python3 freeway_dqn.py                                   # Train + watch
  python3 freeway_dqn.py --no-watch                        # Train headless
  python3 freeway_dqn.py --total-timesteps 500000 --seed 1 # Custom budget
  python3 freeway_dqn.py --load freeway_dqn.pth --eval     # Evaluate saved model
"""

from __future__ import annotations

import argparse
import random
import time
from collections import deque
from dataclasses import dataclass

import ale_py
import gymnasium as gym
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


# =============================================================================
# CONFIGURATION (tweak everything here)
# =============================================================================

@dataclass
class Config:
    env_id: str = "ALE/Freeway-v5"

    # Atari preprocessing
    frame_stack: int = 4
    frame_skip: int = 4
    screen_size: int = 84

    # Training budget
    total_timesteps: int = 1_000_000

    # DQN hyperparameters
    gamma: float = 0.99
    learning_rate: float = 1e-4
    batch_size: int = 32
    # Replay buffer RAM ~= buffer_size * 84 * 84 bytes (~7 KB/step):
    #   50_000 -> ~353 MB | 100_000 -> ~706 MB
    buffer_size: int = 50_000
    learning_starts: int = 10_000
    train_freq: int = 4          # 1 gradient update every N environment steps
    target_update_freq: int = 10_000  # copy online -> target every N env steps
    max_grad_norm: float = 10.0
    use_double_dqn: bool = True  # Set False for vanilla Mnih et al. (2015) DQN

    # Exploration (linear epsilon schedule over env steps)
    eps_start: float = 1.0
    eps_end: float = 0.05
    eps_decay_steps: int = 250_000

    # Logging & checkpointing
    log_every_episodes: int = 10
    rolling_window: int = 20
    save_path: str = "freeway_dqn.pth"

    # Evaluation
    eval_episodes: int = 5

    # Reproducibility
    seed: int = 0


# =============================================================================
# ENVIRONMENT & FRAME STACKING
# =============================================================================

def make_env(cfg: Config, render_mode: str | None = None) -> gym.Env:
    """Create Freeway with standard Atari preprocessing (84x84 grayscale uint8)."""
    gym.register_envs(ale_py)
    # frameskip=1 here because AtariPreprocessing handles frame_skip with max-pooling
    env = gym.make(cfg.env_id, frameskip=1, render_mode=render_mode)
    env = gym.wrappers.AtariPreprocessing(
        env,
        noop_max=30,
        frame_skip=cfg.frame_skip,
        screen_size=cfg.screen_size,
        grayscale_obs=True,
        scale_obs=False,  # Keep uint8 [0, 255] to cut memory usage by 4x
    )
    return env


class FrameStack:
    """Maintains the most recent `n_frames` grayscale uint8 frames for action selection."""

    def __init__(self, n_frames: int = 4) -> None:
        self.n_frames = n_frames
        self.frames: deque[np.ndarray] = deque(maxlen=n_frames)

    def reset(self, frame: np.ndarray) -> np.ndarray:
        self.frames.clear()
        for _ in range(self.n_frames):
            self.frames.append(frame)
        return np.stack(self.frames, axis=0)  # (n_frames, H, W), uint8

    def push(self, frame: np.ndarray) -> np.ndarray:
        self.frames.append(frame)
        return np.stack(self.frames, axis=0)  # (n_frames, H, W), uint8


# =============================================================================
# LOW-MEMORY REPLAY BUFFER
# =============================================================================

class ReplayBuffer:
    """
    Memory-efficient circular replay buffer for Atari frames.

    Instead of storing duplicated (state, next_state) float32 frame stacks
    (~225 KB/step), we store each 84x84 frame ONCE as uint8 (~7 KB/step) and
    reconstruct 4-frame stacks on the fly when sampling a minibatch (~32x less RAM).
    """

    def __init__(self, capacity: int, frame_stack: int = 4, frame_size: int = 84) -> None:
        self.capacity = capacity
        self.frame_stack = frame_stack
        self.ptr = 0
        self.size = 0

        # Pre-allocated contiguous arrays keep memory usage flat and predictable
        self.frames = np.zeros((capacity, frame_size, frame_size), dtype=np.uint8)
        self.actions = np.zeros(capacity, dtype=np.int64)
        self.rewards = np.zeros(capacity, dtype=np.float32)
        self.dones = np.zeros(capacity, dtype=np.bool_)

    def __len__(self) -> int:
        return self.size

    def memory_mb(self) -> float:
        total_bytes = (
            self.frames.nbytes
            + self.actions.nbytes
            + self.rewards.nbytes
            + self.dones.nbytes
        )
        return total_bytes / (1024 ** 2)

    def push(self, frame: np.ndarray, action: int, reward: float, done: bool) -> None:
        """Store a single transition (frame_t, action_t, reward_t, done_t)."""
        self.frames[self.ptr] = frame
        self.actions[self.ptr] = action
        self.rewards[self.ptr] = reward
        self.dones[self.ptr] = done

        self.ptr = (self.ptr + 1) % self.capacity
        self.size = min(self.size + 1, self.capacity)

    def _get_stack(self, idx: int) -> np.ndarray:
        """Reconstruct the `frame_stack` frames ending at `idx`, stopping at episode boundaries."""
        stack = np.empty((self.frame_stack, *self.frames.shape[1:]), dtype=np.uint8)
        curr = idx
        hit_boundary = False

        # Walk backwards from idx; if we hit a previous episode's terminal frame,
        # repeat the first frame of the current episode for all older slots.
        for i in range(self.frame_stack - 1, -1, -1):
            stack[i] = self.frames[curr]
            if i > 0 and not hit_boundary:
                prev = (curr - 1) % self.capacity
                if self.dones[prev] or (self.size < self.capacity and curr == 0):
                    hit_boundary = True
                else:
                    curr = prev
        return stack

    def _sample_indices(self, batch_size: int) -> np.ndarray:
        """Sample valid transition indices that don't cross the ring-buffer write head."""
        if self.size < self.capacity:
            # Last valid index is size - 2 so that next_idx = idx + 1 exists
            return np.random.randint(0, self.size - 1, size=batch_size)

        indices = np.empty(batch_size, dtype=np.int64)
        for i in range(batch_size):
            while True:
                idx = random.randrange(self.capacity)
                # Avoid the write head: idx cannot be ptr-1 (no valid next frame)
                # or ptr..ptr+frame_stack-2 (frame stack would wrap over write head).
                if ((idx - self.ptr + 1) % self.capacity) >= self.frame_stack:
                    indices[i] = idx
                    break
        return indices

    def sample(
        self, batch_size: int, device: torch.device
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """Sample a minibatch and transfer uint8 frames to `device`."""
        indices = self._sample_indices(batch_size)

        obs = np.stack([self._get_stack(int(i)) for i in indices], axis=0)
        next_obs = np.stack(
            [self._get_stack((int(i) + 1) % self.capacity) for i in indices], axis=0
        )

        return (
            torch.from_numpy(obs).to(device),  # uint8; normalized to [0, 1] inside CNN
            torch.from_numpy(self.actions[indices]).to(device),
            torch.from_numpy(self.rewards[indices]).to(device),
            torch.from_numpy(next_obs).to(device),
            torch.from_numpy(self.dones[indices].astype(np.float32)).to(device),
        )


# =============================================================================
# Q-NETWORK (Nature DQN CNN)
# =============================================================================

class CNNQNetwork(nn.Module):
    """Nature DQN CNN: (B, 4, 84, 84) -> (B, action_dim) Q-values."""

    def __init__(self, frame_stack: int, action_dim: int) -> None:
        super().__init__()
        self.conv = nn.Sequential(
            nn.Conv2d(frame_stack, 32, kernel_size=8, stride=4),
            nn.ReLU(),
            nn.Conv2d(32, 64, kernel_size=4, stride=2),
            nn.ReLU(),
            nn.Conv2d(64, 64, kernel_size=3, stride=1),
            nn.ReLU(),
        )
        # Spatial sizes for 84x84 input: 84 -> 20 -> 9 -> 7  =>  64 * 7 * 7 = 3136
        self.head = nn.Sequential(
            nn.Flatten(),
            nn.Linear(64 * 7 * 7, 512),
            nn.ReLU(),
            nn.Linear(512, action_dim),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        # Convert uint8 [0, 255] -> float32 [0, 1] on the fly (saves RAM & PCIe bandwidth)
        x = x.float() / 255.0
        return self.head(self.conv(x))


# =============================================================================
# HELPERS
# =============================================================================

def select_device() -> torch.device:
    if torch.backends.mps.is_available():
        return torch.device("mps")
    if torch.cuda.is_available():
        return torch.device("cuda")
    return torch.device("cpu")


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def linear_epsilon(cfg: Config, step: int) -> float:
    if cfg.eps_decay_steps <= 0:
        return cfg.eps_end
    frac = min(1.0, step / float(cfg.eps_decay_steps))
    return cfg.eps_start + frac * (cfg.eps_end - cfg.eps_start)


def load_weights(model: nn.Module, path: str, device: torch.device) -> None:
    try:
        state_dict = torch.load(path, map_location=device, weights_only=True)
    except TypeError:
        state_dict = torch.load(path, map_location=device)
    model.load_state_dict(state_dict)


@torch.no_grad()
def greedy_action(q_net: CNNQNetwork, state: np.ndarray, device: torch.device) -> int:
    state_t = torch.from_numpy(state).unsqueeze(0).to(device)  # (1, 4, 84, 84) uint8
    return int(q_net(state_t).argmax(dim=1).item())


# =============================================================================
# TRAINING & EVALUATION
# =============================================================================

def train(cfg: Config, load_path: str | None = None) -> CNNQNetwork:
    set_seed(cfg.seed)
    device = select_device()

    env = make_env(cfg)
    action_dim = int(env.action_space.n)  # 3 for Freeway (NOOP, UP, DOWN)

    q_net = CNNQNetwork(cfg.frame_stack, action_dim).to(device)
    if load_path:
        load_weights(q_net, load_path, device)
        print(f"Resumed weights from: {load_path}")

    target_net = CNNQNetwork(cfg.frame_stack, action_dim).to(device)
    target_net.load_state_dict(q_net.state_dict())
    target_net.eval()

    optimizer = torch.optim.Adam(q_net.parameters(), lr=cfg.learning_rate)
    buffer = ReplayBuffer(cfg.buffer_size, cfg.frame_stack, cfg.screen_size)
    frame_stack = FrameStack(cfg.frame_stack)

    print("=" * 64)
    print(f"Minimal {'Double ' if cfg.use_double_dqn else ''}DQN for {cfg.env_id}")
    print("=" * 64)
    print(f"Device: {device} | Actions: {action_dim} (NOOP, UP, DOWN)")
    print(f"Replay buffer: {cfg.buffer_size:,} frames ({buffer.memory_mb():.1f} MB RAM)")
    print(
        f"Steps: {cfg.total_timesteps:,} | batch={cfg.batch_size} | "
        f"lr={cfg.learning_rate} | gamma={cfg.gamma}"
    )
    print()

    recent_returns: deque[float] = deque(maxlen=cfg.rolling_window)
    best_avg = -float("inf")
    episode = 0
    episode_return = 0.0
    last_loss = float("nan")
    start_time = time.time()

    frame, _ = env.reset(seed=cfg.seed)
    state = frame_stack.reset(frame)

    for step in range(cfg.total_timesteps):
        # 1. Select action (epsilon-greedy)
        eps = linear_epsilon(cfg, step)
        if random.random() < eps:
            action = env.action_space.sample()
        else:
            action = greedy_action(q_net, state, device)

        # 2. Step environment and store single frame in ring buffer
        next_frame, reward, terminated, truncated, _ = env.step(action)
        done = bool(terminated or truncated)
        buffer.push(frame, action, float(reward), done)

        episode_return += float(reward)

        if done:
            episode += 1
            recent_returns.append(episode_return)
            avg_ret = float(np.mean(recent_returns))

            if episode % cfg.log_every_episodes == 0:
                elapsed = time.time() - start_time
                sps = (step + 1) / max(elapsed, 1e-6)
                elapsed_str = time.strftime("%H:%M:%S", time.gmtime(elapsed))
                print(
                    f"Ep {episode:4d} | step {step + 1:7,}/{cfg.total_timesteps:,} | "
                    f"ret={episode_return:4.1f} | avg({len(recent_returns):2d})={avg_ret:5.2f} | "
                    f"loss={last_loss:.4f} | eps={eps:.3f} | {sps:5.0f} sps | {elapsed_str}"
                )

            if len(recent_returns) >= cfg.rolling_window and avg_ret > best_avg:
                best_avg = avg_ret
                torch.save(q_net.state_dict(), cfg.save_path)

            episode_return = 0.0
            frame, _ = env.reset(seed=cfg.seed + episode)
            state = frame_stack.reset(frame)
        else:
            frame = next_frame
            state = frame_stack.push(next_frame)

        # 3. Gradient update
        if (
            step >= cfg.learning_starts
            and step % cfg.train_freq == 0
            and len(buffer) > cfg.batch_size
        ):
            b_obs, b_actions, b_rewards, b_next_obs, b_dones = buffer.sample(
                cfg.batch_size, device
            )

            # Current Q(s, a) for the actions that were taken
            q_values = q_net(b_obs).gather(1, b_actions.unsqueeze(1)).squeeze(1)

            # Bellman target: r + gamma * (1 - done) * Q_target(s', a*)
            with torch.no_grad():
                if cfg.use_double_dqn:
                    # Online net picks best action; target net evaluates it
                    best_actions = q_net(b_next_obs).argmax(dim=1, keepdim=True)
                    next_q = target_net(b_next_obs).gather(1, best_actions).squeeze(1)
                else:
                    next_q = target_net(b_next_obs).max(dim=1).values
                target = b_rewards + cfg.gamma * next_q * (1.0 - b_dones)

            loss = F.smooth_l1_loss(q_values, target)

            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            nn.utils.clip_grad_norm_(q_net.parameters(), cfg.max_grad_norm)
            optimizer.step()
            last_loss = float(loss.item())

        # 4. Sync target network periodically
        if step > 0 and step % cfg.target_update_freq == 0:
            target_net.load_state_dict(q_net.state_dict())

    env.close()
    torch.save(q_net.state_dict(), cfg.save_path)
    total_time = time.strftime("%H:%M:%S", time.gmtime(time.time() - start_time))
    print(f"\nTraining complete in {total_time}. Model saved to {cfg.save_path}")
    return q_net


def evaluate(
    cfg: Config,
    q_net: CNNQNetwork | None = None,
    load_path: str | None = None,
    render: bool = True,
) -> None:
    device = select_device()
    env = make_env(cfg, render_mode="human" if render else None)
    action_dim = int(env.action_space.n)

    if q_net is None:
        q_net = CNNQNetwork(cfg.frame_stack, action_dim).to(device)
        assert load_path is not None, "Provide --load <path> when running --eval"
        load_weights(q_net, load_path, device)
    q_net.eval()

    frame_stack = FrameStack(cfg.frame_stack)
    returns: list[float] = []

    print("\n" + "=" * 64)
    print(f"Evaluating greedy policy for {cfg.eval_episodes} episodes...")
    print("=" * 64)

    for ep in range(cfg.eval_episodes):
        frame, _ = env.reset(seed=cfg.seed + 10_000 + ep)
        state = frame_stack.reset(frame)
        ep_ret = 0.0

        while True:
            action = greedy_action(q_net, state, device)
            frame, reward, terminated, truncated, _ = env.step(action)
            state = frame_stack.push(frame)
            ep_ret += float(reward)
            if terminated or truncated:
                break

        returns.append(ep_ret)
        print(f"[EVAL] Episode {ep + 1}/{cfg.eval_episodes}: score = {ep_ret:.1f}")

    env.close()
    print(f"Mean: {np.mean(returns):.2f} | Std: {np.std(returns):.2f}")


# =============================================================================
# CLI
# =============================================================================

def parse_args(cfg: Config) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Minimal Low-Memory DQN for Atari Freeway")
    parser.add_argument("--total-timesteps", type=int, default=cfg.total_timesteps)
    parser.add_argument("--buffer-size", type=int, default=cfg.buffer_size)
    parser.add_argument("--seed", type=int, default=cfg.seed)
    parser.add_argument("--save-path", type=str, default=cfg.save_path)
    parser.add_argument("--load", type=str, default=None, help="Checkpoint .pth to load")
    parser.add_argument("--eval", action="store_true", help="Skip training and evaluate --load")
    parser.add_argument("--eval-episodes", type=int, default=cfg.eval_episodes)
    parser.add_argument("--no-watch", action="store_true", help="Skip rendering after training")
    parser.add_argument("--no-render", action="store_true", help="Disable window during --eval")
    return parser.parse_args()


def main() -> None:
    cfg = Config()
    args = parse_args(cfg)

    cfg.total_timesteps = args.total_timesteps
    cfg.buffer_size = args.buffer_size
    cfg.seed = args.seed
    cfg.save_path = args.save_path
    cfg.eval_episodes = args.eval_episodes

    if args.eval:
        evaluate(cfg, load_path=args.load, render=not args.no_render)
        return

    q_net = train(cfg, load_path=args.load)
    if not args.no_watch:
        evaluate(cfg, q_net=q_net, render=True)


if __name__ == "__main__":
    main()
