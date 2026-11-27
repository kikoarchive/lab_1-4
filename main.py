import subprocess
from cmath import exp
from math import isfinite, pi, sin, sqrt, tan
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"

N = 1000
DT = 0.001
FS = 1 / DT
DEFAULT_CUTOFF = 100.0
TIME_WINDOW_MS = 100
TIME_TICK_MS = 20


def check_signal(samples):
    if samples.shape != (N,) or not np.isfinite(samples).all():
        raise ValueError(f"Файл має містити {N} скінченних чисел, по одному в рядку.")
    return samples


def read_text_signal(path):
    return check_signal(np.loadtxt(path, encoding="utf-8-sig", ndmin=1))


def convert_bk0_to_dat(source, destination):
    if source.stat().st_size != 2 * N:
        raise ValueError(f"{source.name}: очікується рівно {2 * N} байтів.")

    samples = check_signal(np.fromfile(source, dtype="<i2").astype(float))
    np.savetxt(destination, samples, fmt="%d")
    return samples


def choose_working_signal(output_dir):
    while True:
        choice = input(
            "\nОберіть робочий сигнал:\n"
            "1 — вибрати файл сигналу у Провіднику\n"
            "2 — використати 001.bk0\n"
            "Введіть 1 або 2 та натисніть Enter: "
        ).strip()

        if choice == "2":
            source = ROOT / "001.bk0"
            samples = convert_bk0_to_dat(source, output_dir / "001.dat")
            return source.stem, samples

        if choice != "1":
            print("Потрібно ввести 1 або 2.")
            continue

        command = r"""
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Windows.Forms
[Console]::OutputEncoding = [System.Text.UTF8Encoding]::new($false)

$dialog = New-Object System.Windows.Forms.OpenFileDialog
$dialog.Title = 'Виберіть файл робочого сигналу'
$dialog.InitialDirectory = (Get-Location).Path
$dialog.Filter = 'Текстові сигнали (*.txt;*.dat;*.tst)|*.txt;*.dat;*.tst|Двійкові сигнали (*.bk0)|*.bk0'
$dialog.CheckFileExists = $true

try {
    if ($dialog.ShowDialog() -eq [System.Windows.Forms.DialogResult]::OK) {
        [Console]::Write($dialog.FileName)
    }
}
finally {
    $dialog.Dispose()
}
"""
        result = subprocess.run(
            ["powershell.exe", "-NoProfile", "-STA", "-Command", command],
            cwd=ROOT,
            capture_output=True,
            encoding="utf-8",
            errors="replace",
        )

        if result.returncode != 0:
            print("Не вдалося відкрити вікно вибору файлу. Спробуйте ще раз або виберіть 2.")
            continue

        file_path = result.stdout.strip()
        if not file_path:
            print("Вибір скасовано.")
            continue

        source = Path(file_path)
        try:
            if source.suffix.lower() == ".bk0":
                samples = convert_bk0_to_dat(
                    source, output_dir / f"{source.stem}.dat"
                )
            else:
                samples = read_text_signal(source)
        except (OSError, ValueError) as error:
            print(f"Не вдалося прочитати {source.name}: {error}")
            continue

        return source.stem, samples


def create_test_signal(path):
    samples = []
    for i in range(N):
        t = i * DT
        value = (
            230 * sin(2 * pi * 50 * t)
            + 110 * sin(2 * pi * 60 * t)
            + 36 * sin(2 * pi * 400 * t)
        )
        samples.append(value)

    np.savetxt(path, samples, fmt="%.17g")
    return np.array(samples)


def ask_number(prompt, default):
    entered = input(f"{prompt} [{default:g}]: ").strip()
    value = float(entered.replace(",", ".")) if entered else default
    if not isfinite(value):
        raise ValueError("Параметр має бути скінченним числом.")
    return value


def filter_first_order(samples, cutoff, highpass):
    # y[i] = b0*x[i] + b1*x[i-1] - a1*y[i-1].
    g = tan(pi * cutoff * DT)
    denominator = 1 + g
    a1 = (g - 1) / denominator

    if highpass:
        b0 = 1 / denominator
        b1 = -b0
    else:
        b0 = g / denominator
        b1 = b0

    output = []
    x1 = y1 = 0.0
    for x0 in samples:
        y0 = b0 * x0 + b1 * x1 - a1 * y1
        output.append(y0)
        x1, y1 = x0, y0
    return output


def filter_second_order(samples, cutoff, highpass):
    # y[i] = b0*x[i] + b1*x[i-1] + b2*x[i-2] - a1*y[i-1] - a2*y[i-2].
    g = tan(pi * cutoff * DT)
    denominator = 1 + sqrt(2) * g + g**2
    a1 = 2 * (g**2 - 1) / denominator
    a2 = (1 - sqrt(2) * g + g**2) / denominator

    if highpass:
        b0 = 1 / denominator
        b1 = -2 * b0
    else:
        b0 = g**2 / denominator
        b1 = 2 * b0
    b2 = b0

    output = []
    x1 = x2 = y1 = y2 = 0.0
    for x0 in samples:
        y0 = b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2
        output.append(y0)
        x2, x1 = x1, x0
        y2, y1 = y1, y0
    return output


def direct_dft(samples, count):
    # X[k] = DT * sum(x[i] * exp(-j * 2*pi*i*k/N), i = 0..N-1).
    coefficients = []
    for k in range(count):
        total = 0j
        for i, value in enumerate(samples):
            angle = -2j * pi * i * k / N
            total += value * exp(angle)
        coefficients.append(DT * total)
    return np.array(coefficients)


def plot_filtering(name, samples, cutoff, unit, is_test, output_dir):
    time_ms = np.arange(N) * DT * 1000
    full_time_limit = N * DT * 1000

    if is_test:
        time_limit = TIME_WINDOW_MS
        time_ticks = range(0, int(time_limit) + 1, TIME_TICK_MS)
    else:
        time_limit = full_time_limit
        time_ticks = range(0, int(time_limit) + 1, 50)

    figure, axes = plt.subplots(2, 2, figsize=(14, 9), layout="constrained")
    figure.suptitle(f"{name} — ФНЧ і ФВЧ, частота зрізу {cutoff:g} Гц")

    filters = (filter_first_order, filter_second_order)

    for order, filter_signal in enumerate(filters, start=1):
        low = filter_signal(samples, cutoff, highpass=False)
        high = filter_signal(samples, cutoff, highpass=True)

        np.savetxt(
            output_dir / f"{name}.da{order}",
            np.column_stack((low, high)),
            fmt="%.12g",
        )

        low_axis, high_axis = axes[order - 1]

        for axis, values, label, color in (
            (low_axis, low, "ФНЧ", "tab:orange"),
            (high_axis, high, "ФВЧ", "tab:green"),
        ):
            axis.plot(time_ms, samples, label="Вхід", color="tab:blue")
            axis.plot(time_ms, values, label=label, color=color)
            axis.set(
                title=f"{label} — порядок {order}",
                xlabel="Час, мс",
                ylabel=unit,
                xlim=(0, time_limit),
            )
            axis.set_xticks(time_ticks)
            axis.grid(alpha=0.3)
            axis.legend()

    figure.savefig(output_dir / f"{name}_filters.png", dpi=150)


def plot_fourier(name, samples, coefficients, unit, output_dir):
    time = np.arange(N) * DT
    k = np.arange(N)

    figure, (wave, spectrum) = plt.subplots(
        2, 1, figsize=(12, 8), layout="constrained"
    )
    figure.suptitle(f"{name} — пряме дискретне перетворення Фур'є")

    wave.plot(time, samples, color="tab:blue")
    wave.set(title="A = f(t)", xlabel="Час t, с", ylabel=unit)
    wave.grid(alpha=0.3)

    spectrum.plot(k, np.abs(coefficients), color="tab:orange")
    spectrum.set(
        title="A = f(k)",
        xlabel="Номер спектрального відліку k",
        ylabel=f"|X[k]|, {unit}·с",
        xlim=(0, N - 1),
    )
    spectrum.grid(alpha=0.3)
    spectrum.set_xticks(range(0, N, 50))

    figure.savefig(output_dir / f"{name}_fourier.png", dpi=150)


def main():
    work_dir = RESULTS / "work"
    test_dir = RESULTS / "test"
    work_dir.mkdir(parents=True, exist_ok=True)
    test_dir.mkdir(parents=True, exist_ok=True)

    work_name, work_samples = choose_working_signal(work_dir)

    cutoff = DEFAULT_CUTOFF
    change_parameters = input(
        "Змінити параметри? [Enter — ні, т — так]: "
    ).strip().lower()

    if change_parameters == "т":
        cutoff = ask_number("Частота зрізу для обох сигналів, Гц", DEFAULT_CUTOFF)
        if not 0 < cutoff < FS / 2:
            raise ValueError(f"Частота зрізу має бути між 0 і {FS / 2:g} Гц.")

        gain = ask_number("Множник для робочого сигналу", 1.0)
        offset = ask_number("Зсув для робочого сигналу", 0.0)
        work_samples = check_signal(work_samples * gain + offset)

    test_file = test_dir / "test.tst"
    test_samples = create_test_signal(test_file)

    signals = (
        (work_name, work_samples, "од. відліку", False, work_dir),
        (test_file.stem, test_samples, "В", True, test_dir),
    )

    # Рисунки 1 і 2. Фільтрація та часові графіки.
    for name, samples, unit, is_test, output_dir in signals:
        np.savetxt(output_dir / f"{name}.dat", samples, fmt="%.17g")
        plot_filtering(name, samples, cutoff, unit, is_test, output_dir)

    # Рисунки 3 і 4. ДПФ та графіки A = f(t), A = f(k).
    for name, samples, unit, _is_test, output_dir in signals:
        coefficients = direct_dft(samples, N)
        plot_fourier(name, samples, coefficients, unit, output_dir)

    print(f"Результати для робочого сигналу: {work_dir}")
    print(f"Результати для тестового сигналу: {test_dir}")
    plt.show()


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\nЗапуск скасовано.")
    except (OSError, ValueError) as error:
        print(f"Помилка: {error}")