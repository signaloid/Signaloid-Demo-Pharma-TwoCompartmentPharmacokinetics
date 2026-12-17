/*
 *	Copyright (c) 2024-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#include <math.h>
#include <ctype.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <errno.h>
#include <uxhw.h>
#include <assert.h>
#include "utilities.h"
#include "common.h"

void
printUsage(void)
{
	fprintf(stderr, "PopPK Uncertainty Propagation: Two-compartment PK model\n");
	fprintf(stderr, "\n");
	fprintf(
		stderr,
		"Usage: Valid command-line arguments are:\n"
		"	[-i, --input <Path to input CSV file : str>] (Read inputs from file.)\n"
		"	[-o, --output <Path to output CSV file : str>] (Specify the output file.)\n"
		"	[-S, --select-output <output : int (Default: %d)>] (Compute 0-indexed output. Only output 0 exists.)\n"
		"	[-M, --multiple-executions <Number of executions : int (Default: 1)>] (Monte Carlo mode. Also enables timing.)\n"
		"	[-T, --time] (Timing mode: Times and prints the timing of the kernel execution.)\n"
		"	[-v, --verbose] (Verbose mode: Not supported.)\n"
		"	[-j, --json] (Print output in JSON format.)\n"
		"	[-h, --help] (Display this help message.)\n"
		"	[-d, --dose <dose in mg: double (Default: %.1f)>]\n"
		"	[-t, --time-point <observation time in hours: double (Default: %.1f)>]\n"
		"	[-f, --param-CL <clearance L/h: double (Default: Lognormal(%.4f, %.2f))>]\n"
		"	[-g, --param-V1 <central volume L: double (Default: Lognormal(%.4f, %.2f))>]\n"
		"	[-k, --param-Q <inter-compartmental clearance L/h: double (Default: Lognormal(%.4f, %.2f))>]\n"
		"	[-l, --param-V2 <peripheral volume L: double (Default: Lognormal(%.4f, %.2f))>]\n"
		"	[-p, --param-ka <absorption rate 1/h: double (Default: Lognormal(%.4f, %.2f))>]\n",
		kOutputDistributionIndexTwocpt,
		kDefaultDose,
		kDefaultTimePoint,
		kDefaultCLLogMean, kDefaultCLLogSd,
		kDefaultV1LogMean, kDefaultV1LogSd,
		kDefaultQLogMean, kDefaultQLogSd,
		kDefaultV2LogMean, kDefaultV2LogSd,
		kDefaultKaLogMean, kDefaultKaLogSd
	);
	fprintf(stderr, "\n");

	return;
}

/**
 *	@brief	Set the default values for the command line arguments.
 *
 *	@param	arguments	: command line arguments pointer.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
setDefaultCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Older GCC versions have a bug which gives a spurious warning for the C universal zero
	 *	initializer `{0}`. Any workaround makes the code less portable or prevents the common code
	 *	from adding new fields to the `CommonCommandLineArguments` struct. Therefore, we surpress
	 *	this warning.
	 *
	 *	See https://gcc.gnu.org/bugzilla/show_bug.cgi?id=53119.
	 */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
	*arguments = (CommandLineArguments) {
		.common             = (CommonCommandLineArguments) { 0 },
		.kernelParameters   = (KernelParameters) {
			.dose       = kDefaultDose,
			.timePoint  = kDefaultTimePoint,
		},
	};
#pragma GCC diagnostic pop

	return kCommonConstantReturnTypeSuccess;
}

#ifdef NO_OS_AVAILABLE
CommonConstantReturnType
setNoOSCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fputs("Error: The provided pointer to arguments is NULL.\n", stderr);

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Start from the defaults so that every demo-specific field is
	 *	initialized, then override the ones the no-OS build fixes. The
	 *	`common` sub-struct is zeroed by this call, so it is set explicitly
	 *	below. There is a single output, so the selection is output 0, as
	 *	it is when no `-S` is given.
	 */
	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	arguments->common.numberOfMonteCarloIterations  = 1;
	arguments->common.outputSelect                  = kOutputDistributionIndexTwocpt;
	arguments->common.isTimingEnabled               = false;
	arguments->common.isMonteCarloMode              = false;
	arguments->common.isOutputJSONMode              = false;
	arguments->common.isWriteToFileEnabled          = false;
	arguments->common.isInputFromFileEnabled        = false;

	return kCommonConstantReturnTypeSuccess;
}
#endif

CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments)
{
#ifdef NO_OS_AVAILABLE
	/*
	 *	The no-OS build has no command line to parse, so ignore `argc` and
	 *	`argv` and use the hard-coded configuration instead.
	 */
	(void) argc;
	(void) argv;

	puts("Using hard coded command line arguments");

	return setNoOSCommandLineArguments(arguments);

#else
	const char *    doseArg         = NULL;
	const char *    timePointArg    = NULL;
	const char *    paramCLArg      = NULL;
	const char *    paramV1Arg      = NULL;
	const char *    paramQArg       = NULL;
	const char *    paramV2Arg      = NULL;
	const char *    paramKaArg      = NULL;

	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Demo-specific CLI options.
	 *	Common code reserves: i, o, S, T, M, v, j, h.
	 *	We use: d, t, f, g, k, l, p.
	 */
	DemoOption options[] = {
		{ .opt = "d", .optAlternative = "dose",       .hasArg = true, .foundArg = &doseArg,      .foundOpt = NULL },
		{ .opt = "t", .optAlternative = "time-point", .hasArg = true, .foundArg = &timePointArg, .foundOpt = NULL },
		{ .opt = "f", .optAlternative = "param-CL",   .hasArg = true, .foundArg = &paramCLArg,   .foundOpt = NULL },
		{ .opt = "g", .optAlternative = "param-V1",   .hasArg = true, .foundArg = &paramV1Arg,   .foundOpt = NULL },
		{ .opt = "k", .optAlternative = "param-Q",    .hasArg = true, .foundArg = &paramQArg,    .foundOpt = NULL },
		{ .opt = "l", .optAlternative = "param-V2",   .hasArg = true, .foundArg = &paramV2Arg,   .foundOpt = NULL },
		{ .opt = "p", .optAlternative = "param-ka",   .hasArg = true, .foundArg = &paramKaArg,   .foundOpt = NULL },
		{ 0 },
	};

	if (parseArgs(argc, argv, &arguments->common, options) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: Parsing command line arguments failed.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isHelpEnabled)
	{
		printUsage();

		exit(EXIT_SUCCESS);
	}

	/*
	 *	There is a single output, so it is also the default. Reject any other selection.
	 */
	if (!arguments->common.isOutputSelected)
	{
		arguments->common.outputSelect = kOutputDistributionIndexTwocpt;
	}
	else if (arguments->common.outputSelect >= kOutputDistributionIndexMax)
	{
		fprintf(stderr, "Error: Wrong output selection.\n");

		return kCommonConstantReturnTypeError;
	}

	arguments->kernelParameters.isInputFromFileEnabled = arguments->common.isInputFromFileEnabled;

	/*
	 *	Monte Carlo mode does not support input from file.
	 */
	if ((arguments->common.isMonteCarloMode) && (arguments->common.isInputFromFileEnabled))
	{
		fprintf(stderr, "Error: Monte Carlo mode does not support input from file.\n");

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isVerbose)
	{
		fprintf(stderr, "Warning: Verbose mode not supported. Continuing in non-verbose mode.\n");
	}

	/*
	 *	Parse dose.
	 */
	if (doseArg != NULL)
	{
		double parsedDose;

		if (parseDoubleChecked(doseArg, &parsedDose) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: Dose must be a real number.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if (parsedDose <= 0.0)
		{
			fprintf(stderr, "Error: Dose must be positive.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.dose = parsedDose;
	}

	/*
	 *	Parse time point.
	 */
	if (timePointArg != NULL)
	{
		double parsedTimePoint;

		if (parseDoubleChecked(timePointArg, &parsedTimePoint) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: Time point must be a real number.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if (parsedTimePoint <= 0.0)
		{
			fprintf(stderr, "Error: Time point must be positive.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.timePoint = parsedTimePoint;
	}

	/*
	 *	Parse individual PK parameter overrides.
	 *	Each parameter override sets the corresponding input variable to a fixed scalar value,
	 *	bypassing the default distributional assignment from UxHw API calls.
	 */
	struct
	{
		const char *            arg;
		InputDistributionIndex  index;
		const char *            name;
	}
	paramOverrides[] = {
		{ paramCLArg, kInputDistributionIndexCL, "CL" },
		{ paramV1Arg, kInputDistributionIndexV1, "V1" },
		{ paramQArg,  kInputDistributionIndexQ,  "Q"  },
		{ paramV2Arg, kInputDistributionIndexV2, "V2" },
		{ paramKaArg, kInputDistributionIndexKa, "ka" },
	};
	size_t numOverrides = sizeof(paramOverrides) / sizeof(paramOverrides[0]);

	for (size_t i = 0; i < numOverrides; i++)
	{
		if (paramOverrides[i].arg != NULL)
		{
			double parsedValue;

			if (parseDoubleChecked(paramOverrides[i].arg, &parsedValue) != kCommonConstantReturnTypeSuccess)
			{
				fprintf(stderr, "Error: %s must be a real number.\n", paramOverrides[i].name);
				printUsage();

				return kCommonConstantReturnTypeError;
			}

			if (parsedValue <= 0.0)
			{
				fprintf(stderr, "Error: %s must be positive.\n", paramOverrides[i].name);
				printUsage();

				return kCommonConstantReturnTypeError;
			}

			arguments->kernelParameters.inputVariables[paramOverrides[i].index]     = parsedValue;
			arguments->kernelParameters.isInputVariableSet[paramOverrides[i].index] = true;
		}
	}

	return kCommonConstantReturnTypeSuccess;

#endif
}
