[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Pharma-TwoCompartmentPharmacokinetics#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Pharma-TwoCompartmentPharmacokinetics#gh-light-mode-only)

# Population Pharmacokinetic Modeling

The distribution of plasma drug concentration after an oral dose, when the pharmacokinetic parameters vary across a patient population.

## Overview

Patients absorb, distribute, and clear a drug at different rates, so the same dose gives a different plasma concentration in each patient. Population pharmacokinetic (PopPK) modeling describes that spread with distributions over the model parameters. A dosing decision then needs the distribution of the concentration, not only its mean. The fraction of patients below a therapeutic level, or above a toxic one, lives in the tails.

This application evaluates a two-compartment pharmacokinetic model with first-order oral absorption. It uses the closed-form solution from the Torsten pharmacometrics library [1, 2], so it needs no ODE solver. The five model parameters (CL, V1, Q, V2, ka) have lognormal distributions, and the output is the plasma concentration at an observation time.

When running on the Signaloid UxHw® acceleration platform, the application carries each parameter as a distribution and evaluates the model once, with no sampling loop. The same source code also runs natively as a Monte Carlo simulation, using the UxHw compatibility layer with the GNU Scientific Library (GSL).

### Features

This application calculates:
- **Plasma concentration**: The distribution of the plasma concentration C(t) at a chosen observation time after a single oral dose.

You can set:
- the dose and the observation time,
- any of the five parameters to a fixed value instead of its population distribution,
- all five parameters from a CSV file of posterior samples, for example from a Bayesian PopPK fit.

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-Pharma-TwoCompartmentPharmacokinetics.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application.

### Choosing a core

The default core, a C0Pro Mercury core at precision 64, gives an accurate distribution for the plasma concentration. The results below come from accuracy runs against a native Monte Carlo reference:

| Core type | Suitability |
|---|---|
| Mercury | Recommended. The mean, variance and skew match native Monte Carlo from precision 32 up, and the error halves each time the precision doubles. |
| Jupiter | Precision 8 to 32 only. From precision 64 the run exceeds the memory of a Jupiter core. |
| Europa | Works with `DependencyTracking: Advanced`, but is less accurate than Mercury at equal precision. It does not run with dependency tracking set to `None`. |
| Athens, Rome | Not suitable. With `DependencyTracking: Basic` the distribution is about 60 percent too wide in variance, and with `None` it is wrong. |

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation using GSL to generate samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

On macOS, install the Xcode Command Line Tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw compatibility shim in `submodules/compat`. Run `make clean` to remove the build artifacts.

### Execution

Run in Monte Carlo mode with 100,000 iterations, for a 500 mg dose observed after 4 hours:
```bash
./demo-native-mc -M 100000 -d 500 -t 4
```

The results are in `data.out`.
The first line has the execution time in microseconds.
The next lines have the 100,000 output samples.

> **Note:** Without `-M`, the native build evaluates the model once, with a *single sample* from the compatibility layer, so it prints one sample of the concentration. The distributional result comes from running on the Signaloid platform. Use Monte Carlo mode (`-M N`) for a representative native result.

## Command-line options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-S` | `--select-output` | int | 0 | Select the output. There is one output, `-S 0`. See [Outputs](#outputs) |
| `-d` | `--dose` | double | 1000 | Oral dose in mg |
| `-t` | `--time-point` | double | 12 | Observation time in hours after the dose. Must be positive |
| `-f` | `--param-CL` | double | Lognormal | Fix the clearance CL (L/h) to a value |
| `-g` | `--param-V1` | double | Lognormal | Fix the central volume V1 (L) to a value |
| `-k` | `--param-Q` | double | Lognormal | Fix the inter-compartmental clearance Q (L/h) to a value |
| `-l` | `--param-V2` | double | Lognormal | Fix the peripheral volume V2 (L) to a value |
| `-p` | `--param-ka` | double | Lognormal | Fix the absorption rate constant ka (1/h) to a value |
| `-i` | `--input` | string | - | Read the five parameters from a CSV file of samples. Not supported with `-M` |
| `-o` | `--output` | string | - | Write the output to a CSV file. Not supported with `-M` |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo iterations (only needed for local execution) |
| `-T` | `--time` | flag | false | Print the execution time of the kernel |
| `-j` | `--json` | flag | false | Print the output in JSON format |
| `-h` | `--help` | flag | false | Display the help message |

**Note**: When running on Signaloid's platform, do not set `-M`. The platform's distribution arithmetic gives the output distribution in a single execution, and `-M` selects the sample-statistics path, which would report a variance of zero.

### Input file

`inputs/input-twocpt.csv` holds 1000 synthetic posterior samples of the five parameters, with the headers `CL`, `V1`, `Q`, `V2` and `ka`. Pass it with `-i`. On the Signaloid platform, each column becomes the distribution of that parameter. See [`inputs/README.md`](inputs/README.md).

## Outputs

| `-S` | Output | Type | Description |
|------|--------|------|-------------|
| 0 | `C_twocpt` | Distribution | Plasma concentration C(t) in mg/L at the observation time, after a single oral dose. |

There is a single output, so `-S 0` is also the selection of all outputs.

## Model

### Two-compartment model with oral absorption

The drug moves from the gut into a central compartment (plasma) at the first-order rate $k_a$. It exchanges with a peripheral compartment (tissue) and is eliminated from the central compartment:

```
  Gut --ka--> Central --k12--> Peripheral
                 |    <--k21--
                k10
                 |
                 v
            Elimination
```

The micro-rate constants come from the clearances and volumes:

$$k_{10} = \frac{CL}{V_1}, \qquad k_{12} = \frac{Q}{V_1}, \qquad k_{21} = \frac{Q}{V_2}$$

The disposition rates $\alpha > \beta$ are the roots of

$$\lambda^2 - (k_{10} + k_{12} + k_{21})\,\lambda + k_{10}\,k_{21} = 0$$

and the plasma concentration after a single oral dose $D$ at time zero is

$$C(t) = \frac{D\,k_a}{V_1} \left[ \frac{A}{k_a - \alpha}\left(e^{-\alpha t} - e^{-k_a t}\right) + \frac{B}{k_a - \beta}\left(e^{-\beta t} - e^{-k_a t}\right) \right]$$

with

$$A = \frac{\alpha - k_{21}}{\alpha - \beta}, \qquad B = \frac{k_{21} - \beta}{\alpha - \beta} = 1 - A$$

This is the same closed form as the two-compartment solver of Torsten [1, 2], restricted to a single oral dose.

### Parameter distributions

Each parameter has a lognormal distribution with a log-scale standard deviation of 0.25, about a 25 percent coefficient of variation. The medians are illustrative values for a two-compartment oral drug:

| Parameter | Meaning | Median |
|---|---|---|
| CL | Clearance | 10 L/h |
| V1 | Central volume | 35 L |
| Q | Inter-compartmental clearance | 15 L/h |
| V2 | Peripheral volume | 105 L |
| ka | Absorption rate constant | 2.5 1/h |

## Implementation details

### One model, two backends

The model in `twocpt.c` is written once, in plain arithmetic, and both kernels call it:

- **Monte Carlo** (native build, GSL compatibility layer): every UxHw distribution constructor returns one random sample, so each iteration of the Monte Carlo kernel evaluates the model once.
- **Distributional** (Signaloid platform): the same calls return full distributions, so a single evaluation gives the distribution of the concentration.

### Forms that keep the distribution well behaved

The code uses two algebraically equivalent forms that suit distributional arithmetic better than the textbook ones:

- The discriminant of the quadratic is evaluated as $(k_{10} + k_{12} - k_{21})^2 + 4\,k_{12}\,k_{21}$, rather than as $(k_{10} + k_{12} + k_{21})^2 - 4\,k_{10}\,k_{21}$. The first form is a sum of non-negative terms, so its distribution cannot reach below zero, where the square root would fail.
- $A$ and $B$ divide by the square root of the discriminant, which equals $\alpha - \beta$, rather than by the difference $\alpha - \beta$ itself. The difference of two dependent distributions can straddle zero, while the square root of the discriminant is strictly positive.

## Expected results

Native Monte Carlo, 100,000 iterations, `GSL_RNG_SEED=1`, 1000 mg dose:

| Time (h) | Mean (mg/L) | Variance | 5th percentile | Median | 95th percentile |
|---|---|---|---|---|---|
| 1 | 16.18 | 6.87 | 12.16 | 16.04 | 20.74 |
| 4 | 4.473 | 1.18 | 2.73 | 4.45 | 6.30 |
| 12 (default) | 1.956 | 0.366 | 1.06 | 1.90 | 3.03 |
| 24 | 1.071 | 0.161 | 0.50 | 1.03 | 1.80 |

The concentration distribution is right-skewed at every time, most of all in the elimination phase (skewness 0.53 at 12 hours and 0.69 at 24 hours). At 24 hours the 95th percentile is about 1.8 times the median, so a dose chosen to keep the median patient above a threshold leaves a long upper tail of patients well above it.

## Repository structure

```
.
├── README.md                    # This file
├── LICENSE                      # MIT License (twocpt.c/h also carry the Torsten BSD 3-Clause notice)
├── Makefile                     # Native Monte Carlo build (make local-build)
├── signaloid.yaml               # Signaloid platform configuration
├── inputs/
│   └── input-twocpt.csv         # 1000 synthetic posterior samples of the parameters
├── src/
│   ├── main.c                   # Entry point and output handling
│   ├── kernel.c                 # Kernel interface, input distributions and shared model call
│   ├── kernel-uxhw.c            # UxHw kernel (one distributional pass)
│   ├── kernel-monte-carlo.c     # Monte Carlo kernel (one sample per iteration)
│   ├── twocpt.c                 # Two-compartment analytical solution
│   ├── utilities.c              # Command-line parsing
│   └── config.mk                # Source list for the Signaloid build
└── submodules/
    ├── common/                  # Command-line parsing and output routines
    └── compat/                  # UxHw compatibility layer for native builds
```

## References

1. Torsten, a library of C++ functions that support applications of Stan in pharmacometrics, Metrum Research Group. [github.com/metrumresearchgroup/Torsten](https://github.com/metrumresearchgroup/Torsten)
2. C. C. Margossian, Y. Zhang and W. R. Gillespie, "Flexible and efficient Bayesian pharmacometrics modeling using Stan and Torsten, Part I," CPT Pharmacometrics Syst. Pharmacol. 11(9), 1151–1169, 2022. [doi:10.1002/psp4.12812](https://doi.org/10.1002/psp4.12812)
3. [Signaloid Developer Documentation](https://docs.signaloid.io)
4. [UxHw API Reference](https://docs.signaloid.io/docs/uxhw-api/)

## License

See [LICENSE](LICENSE).

The two-compartment solution in `src/twocpt.c` follows the analytical solver of the Torsten library [1], Copyright (c) 2015–2021, Torsten Developers and their Assignees, which is distributed under the BSD 3-Clause License. `src/twocpt.c` and `src/twocpt.h` carry its notice.
