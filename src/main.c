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

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdbool.h>
#include <time.h>
#include <uxhw.h>
#include "utilities.h"
#include "kernel.h"

#ifdef NO_OS_AVAILABLE

void
returnZeroNoOS(void);
#endif

int
main(int argc, char *  argv[])
{
	CommandLineArguments        arguments = (CommandLineArguments) { 0 };
	double                      inputVariables[kInputDistributionIndexMax];
	const char *                expectedInputHeaders[kInputDistributionIndexMax] = {
		"CL",
		"V1",
		"Q",
		"V2",
		"ka"
	};
	double                      outputVariables[kOutputDistributionIndexMax]        = { 0 };
	const char *                outputVariableNames[kOutputDistributionIndexMax]    = {
		"C_twocpt"
	};
	const char *                outputVariableDescriptions[kOutputDistributionIndexMax] = {
		"Two-compartment plasma concentration (mg/L)"
	};
	kOutputVariableTypeIndex    outputVariableTypes[kOutputDistributionIndexMax] = {
		[kOutputDistributionIndexTwocpt] = kOutputVariableTypeDistribution,
	};
	double *                    monteCarloOutputSamples         = NULL;
	MeanAndVariance             monteCarloOutputMeanAndVariance = { 0 };
	clock_t                     start = 0;
	clock_t                     end;
	clock_t                     cpuTimeInClockTicks = 0;

	/*
	 *	Get command line arguments.
	 */
	if (getCommandLineArguments(argc, argv, &arguments) != kCommonConstantReturnTypeSuccess)
	{
		return EXIT_FAILURE;
	}

	/*
	 *	Read input distributions from CSV if input from file is enabled.
	 *	The CSV must contain the headers CL, V1, Q, V2, ka.
	 */
	if (arguments.common.isInputFromFileEnabled)
	{
		if (readInputDoubleDistributionsFromCSV(
				arguments.common.inputFilePath,
				expectedInputHeaders,
				inputVariables,
				kInputDistributionIndexMax
		))
		{
			fprintf(stderr, "Error: Could not read from input CSV file \"%s\".\n", arguments.common.inputFilePath);

			return EXIT_FAILURE;
		}
	}

	/*
	 *	`monteCarloOutputSamples` holds one sample per Monte Carlo iteration. In UxHw mode the
	 *	iteration count is 1 and it holds the single distributional result.
	 */
	monteCarloOutputSamples = (double *) checkedMalloc(
		arguments.common.numberOfMonteCarloIterations * sizeof(double),
		__FILE__,
		__LINE__
	);

	/*
	 *	Start timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		start = clock();
	}

	/*
	 *	Dispatch to the mode-specific kernel. The Monte Carlo loop lives inside
	 *	`calculateOutputMonteCarlo`. UxHw mode runs the model once inside `calculateOutputUxHw`.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		calculateOutputMonteCarlo(
			&arguments.kernelParameters,
			arguments.common.numberOfMonteCarloIterations,
			inputVariables,
			outputVariables,
			monteCarloOutputSamples
		);

		/*
		 *	If not doing UxHw version, then approximate the cost of the third phase of
		 *	Monte Carlo (post-processing), by calculating the mean and variance.
		 */
		monteCarloOutputMeanAndVariance = calculateMeanAndVarianceOfDoubleSamples(
			monteCarloOutputSamples,
			arguments.common.numberOfMonteCarloIterations
		);
		outputVariables[arguments.common.outputSelect] = monteCarloOutputMeanAndVariance.mean;
	}
	else
	{
		calculateOutputUxHw(
			&arguments.kernelParameters,
			inputVariables,
			outputVariables,
			monteCarloOutputSamples
		);
	}

	/*
	 *	Stop timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		end                 = clock();
		cpuTimeInClockTicks = end - start;
	}

	/*
	 *	Print json outputs if in JSON output mode.
	 */
	if (arguments.common.isOutputJSONMode)
	{
		printJSONFormattedOutput(
			&arguments.common,
			monteCarloOutputSamples,
			outputVariables,
			outputVariableDescriptions,
			kOutputDistributionIndexMax,
			"Population pharmacokinetics: two-compartment plasma concentration",
			outputVariableTypes
		);
	}
	/*
	 *	Print human-consumable output if not in JSON output mode.
	 */
	else
	{
		printHumanConsumableOutput(
			&arguments.common,
			kOutputDistributionIndexMax,
			outputVariables,
			outputVariableNames,
			outputVariableDescriptions,
			monteCarloOutputSamples,
			outputVariableTypes
		);
	}

	/*
	 *	Print timing if timing is enabled.
	 */
	if (arguments.common.isTimingEnabled)
	{
		printf("\nCPU time used: %lf seconds\n", ((double) cpuTimeInClockTicks) / CLOCKS_PER_SEC);
	}

	/*
	 *	Save Monte Carlo data to "data.out" if in Monte Carlo mode.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		saveMonteCarloDoubleDataToDataDotOutFile(
			monteCarloOutputSamples,
			((uint64_t) cpuTimeInClockTicks) * 1000000 / CLOCKS_PER_SEC,
			arguments.common.numberOfMonteCarloIterations
		);
	}
	/*
	 *	Save outputs to file if not in Monte Carlo mode and write to file is enabled.
	 */
	else
	{
		if (arguments.common.isWriteToFileEnabled)
		{
			if (writeOutputDoubleDistributionsToCSV(
					arguments.common.outputFilePath,
					outputVariables,
					outputVariableNames,
					kOutputDistributionIndexMax
			))
			{
				fprintf(stderr, "Error: Could not write to output CSV file \"%s\".\n", arguments.common.outputFilePath);

				return EXIT_FAILURE;
			}
		}
	}

	/*
	 *	Free allocations.
	 */
	free(monteCarloOutputSamples);
#ifdef NO_OS_AVAILABLE
	returnZeroNoOS();
#else

	return EXIT_SUCCESS;

#endif
}
