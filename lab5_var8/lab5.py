"""Моделирование систем с задержкой для лабораторной № 5, вариант 8."""

from pathlib import Path

import matplotlib
import numpy as np
from scipy.integrate import solve_ivp

matplotlib.use("Agg")
import matplotlib.pyplot as plt


FIGURES = Path(__file__).resolve().parent / "figs"
DELAY = 2.0
A = np.array([[-4.0, -2.0], [1.0, -2.0]])
A_DELAY = np.array([[1.0, 1.0], [-1.0, -3.0]])
INITIAL_STATE = np.array([1.0, -1.0])


def scalar_solution(time):
    """Точное решение задания 1 вместе с начальной историей."""
    phase = (time - 2.0) % 8.0
    periodic_part = np.where(phase <= 4.0, 2.0 - phase, phase - 6.0)
    return np.select(
        [time < -1.0, time < 0.0, time < 1.5, time < 2.0],
        [-1.0, 2.0 * time + 1.0, 1.0 + time, 4.0 - time],
        default=periodic_part,
    )


def simulate_delayed_system(end_time, *, rtol=1e-9, atol=1e-11):
    """Решить задачу 3 методом шагов с плотным выводом DOP853."""
    def history(_time):
        return INITIAL_STATE.copy()

    delayed_state = history
    state = history(0.0)
    times = []
    states = []
    for start in np.arange(0.0, end_time, DELAY):
        end = min(start + DELAY, end_time)

        def rhs(time, current):
            return A @ current + A_DELAY @ delayed_state(time - DELAY)

        step = solve_ivp(
            rhs, (start, end), state, method="DOP853", dense_output=True,
            rtol=rtol, atol=atol,
        )
        if not step.success:
            raise RuntimeError(step.message)

        step_times = np.linspace(start, end, 161)
        if times:
            step_times = step_times[1:]
        times.append(step_times)
        states.append(step.sol(step_times).T)
        state = step.y[:, -1]
        delayed_state = step.sol

    return np.concatenate(times), np.concatenate(states)


def plot_scalar_solution():
    history_time = np.linspace(-2.0, 0.0, 201)
    solution_time = np.array([0.0, 1.5, 6.0, 10.0, 14.0, 18.0])

    fig, ax = plt.subplots(figsize=(7.2, 2.9), layout="constrained")
    ax.plot(history_time, scalar_solution(history_time), "--", color="0.35",
            linewidth=1.8, label=r"История $\varphi(t)$")
    ax.plot(solution_time, scalar_solution(solution_time), color="#295d9a",
            linewidth=2, label=r"Решение $x(t)$")
    ax.axhline(0, color="0.5", linewidth=0.7)
    ax.axvline(0, color="0.5", linewidth=0.7)
    ax.set(xlim=(-2, 18), ylim=(-2.4, 2.9), xlabel="$t$", ylabel="$x(t)$",
           xticks=np.arange(-2, 19, 2))
    ax.legend(loc="upper right")
    fig.savefig(FIGURES / "task1.pdf")
    plt.close(fig)


def plot_delayed_system(times, states):
    fig, (components, norm) = plt.subplots(1, 2, figsize=(7.5, 3.05), layout="constrained")
    components.plot(times, states[:, 0], color="#295d9a", linewidth=1.6, label="$x_1(t)$")
    components.plot(times, states[:, 1], "--", color="#a34d20", linewidth=1.6, label="$x_2(t)$")
    components.axhline(0, color="0.55", linewidth=0.7)
    components.set(xlim=(0, 20), xlabel="$t$", ylabel="Компоненты состояния")
    components.legend(loc="upper right")

    norm.semilogy(times, np.linalg.norm(states, axis=1), color="#295d9a", linewidth=1.4)
    norm.set(xlim=(times[0], times[-1]), xlabel="$t$", ylabel=r"$\|x(t)\|_2$")
    fig.savefig(FIGURES / "task3.pdf")
    plt.close(fig)


def main():
    plt.rcParams.update({
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.alpha": 0.25,
        "font.size": 9,
        "pdf.fonttype": 42,
    })
    FIGURES.mkdir(exist_ok=True)
    plot_scalar_solution()
    times, states = simulate_delayed_system(60.0)
    plot_delayed_system(times, states)
    for time in (0.0, 2.0, 20.0, 60.0):
        index = np.argmin(abs(times - time))
        print(f"t={time:g}: x={states[index]}, norm={np.linalg.norm(states[index]):.8g}")


if __name__ == "__main__":
    main()
