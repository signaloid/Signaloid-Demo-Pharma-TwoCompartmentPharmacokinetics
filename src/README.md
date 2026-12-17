# Source Code

## `main.c`
Entry point. Parses the command-line arguments, reads the optional input file, calls the UxHw® or Monte Carlo kernel, and prints the outputs.

## `kernel.c/h`
These define the input and output layout, the input distributions, and the
model parameters that the kernels take. They contain the kernel entry points
`calculateOutputUxHw()` and `calculateOutputMonteCarlo()`, and the helpers
both kernels share: `setInputVariables()`, which assigns the lognormal input
distributions or the fixed overrides, and `calculateTwocptConcentration()`,
which calls the model.

## `kernel-uxhw.c/h`
The UxHw kernel. It sets the inputs, unless they were read from file, and
evaluates the model once with no loop over samples.

## `kernel-monte-carlo.c/h`
The Monte Carlo kernel. It loops over the iterations, draws fresh inputs on
every one, and stores one output sample per iteration.

## `twocpt.c/h`
The two-compartment analytical solution with first-order oral absorption. It
follows the analytical solver of the Torsten library and carries its BSD
3-Clause notice.

## `utilities.c/h`
Parse, set, and report the usage of the demo-specific command-line arguments. These methods call methods from `common.c` for the arguments common to all of our C/C++ demo applications.

## `common.c/h`
Utility methods for the command-line arguments common to all of our C/C++ demo applications, and other shared methods, e.g., I/O handling. These source files are symlinks to the files in the repository
[Signaloid-Demo-CommonUtilityRoutines](https://github.com/signaloid/Signaloid-Demo-CommonUtilityRoutines)
which is included as a submodule in `submodules/common`.

## `uxhw.c/h`
Methods that implement the probabilistic versions of the UxHw API (e.g., `UxHwDoubleGaussDist`) with the GNU Scientific Library (GSL) random number generators. This allows native Monte Carlo evaluation without modifying the source code.
These source files are symlinks to the files in the repository
[Signaloid-Demo-UxHwCompatibilityForNativeExecution](https://github.com/signaloid/Signaloid-Demo-UxHwCompatibilityForNativeExecution)
which is included as a submodule in `submodules/compat`.

## `config.mk`
Signaloid cores use this file to identify the source files to build. The top-level `Makefile` also uses it for `make local-build`.

# To Build Natively on Non-Signaloid Platforms

Run `make local-build` from the repository root. It needs GNU Make, a C compiler, and GSL.
