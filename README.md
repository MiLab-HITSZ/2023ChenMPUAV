# 2023ChenMPUAV

MATLAB implementations of BPNNIA, BPHEIA, and BPAIMA for UAV path planning on MPUAV cases 1–6.

## Run the experiments

Open the repository root in a fresh MATLAB session with Statistics and Machine Learning Toolbox installed. Run [test.m](test.m) to compare all six algorithms over 30 trials per case.

```matlab
run('test.m')
disp(report.output)
```

[run_corrected.m](run_corrected.m) writes the individual trials, `means.csv`, and `summary.mat` to a new folder. In the MATLAB workspace, `problemMean`, `problemStd`, and `problemVar` contain the mean, sample standard deviation, and sample variance of meanHV. Rows correspond to cases and columns follow `report.labels`.

## Plotting example

Run [main_2.m](main_2.m) from the repository root to plot risk maps, objective trade-offs, and UAV paths. The script clears the workspace, closes open figures, and runs its own example.

```matlab
run('main_2.m')
```

The original command `run('main.m')` opens the same example through [main.m](main.m).

## Corrections

- Fixed the trial loop so that all 30 runs finish before aggregation. Missing trials no longer count as zeros.
- Corrected meanHV aggregation and separated sample variance from standard deviation.
- Aligned front ranks and parent identifiers after sorting and duplicate removal. Added guards for degenerate populations and constant objectives.
- Corrected path decoding, road distances and building boundaries. Benchmark runs use fixed map inputs.
