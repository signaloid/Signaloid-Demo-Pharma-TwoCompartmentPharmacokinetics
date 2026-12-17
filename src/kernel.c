/*
 *	Copyright (c) 2023-2026, Signaloid.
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

#include <stdbool.h>
#include <stddef.h>
#include <uxhw.h>
#include "kernel.h"
#include "kernel-uxhw.h"
#include "kernel-monte-carlo.h"
#include "twocpt.h"


double
calculateTwocptConcentration(
	const KernelParameters *    kernelParameters,
	double *                    inputVariables)
{
	double concentration;

	/*
	 *	Two-compartment oral absorption PK model, see `twocpt.c`.
	 *	Inputs: CL (clearance), V1 (central volume), Q (inter-compartmental clearance),
	 *	V2 (peripheral volume), ka (absorption rate constant).
	 *
	 *	On the Signaloid platform, each input carries a full probability distribution assigned via
	 *	UxHwDoubleLognormalDist. The analytical solver propagates these distributions through all
	 *	arithmetic operations automatically. See: https://docs.signaloid.io/docs/uxhw-api/
	 */
	twocptAnalyticalSolve(
		inputVariables[kInputDistributionIndexCL],
		inputVariables[kInputDistributionIndexV1],
		inputVariables[kInputDistributionIndexQ],
		inputVariables[kInputDistributionIndexV2],
		inputVariables[kInputDistributionIndexKa],
		kernelParameters->dose,
		kernelParameters->timePoint,
		&concentration
	);

	return concentration;
}

void
setInputVariables(
	const KernelParameters *    kernelParameters,
	double *                    inputVariables)
{
	/*
	 *	Two-compartment PK model inputs (indices 0–4), population PK parameters with
	 *	lognormal prior distributions.
	 *
	 *	UxHwDoubleLognormalDist(mu, sigma) creates a distributional value on the Signaloid platform
	 *	representing a lognormal distribution with log-mean mu and log-standard-deviation sigma.
	 *	In MC mode, it returns a random sample from Lognormal(mu, sigma) via GSL.
	 *	See: https://docs.signaloid.io/docs/uxhw-api/
	 */
	if (kernelParameters->isInputVariableSet[kInputDistributionIndexCL])
	{
		inputVariables[kInputDistributionIndexCL] = kernelParameters->inputVariables[kInputDistributionIndexCL];
	}
	else
	{
		inputVariables[kInputDistributionIndexCL] = UxHwDoubleLognormalDist(kDefaultCLLogMean, kDefaultCLLogSd);
	}

	if (kernelParameters->isInputVariableSet[kInputDistributionIndexV1])
	{
		inputVariables[kInputDistributionIndexV1] = kernelParameters->inputVariables[kInputDistributionIndexV1];
	}
	else
	{
		inputVariables[kInputDistributionIndexV1] = UxHwDoubleLognormalDist(kDefaultV1LogMean, kDefaultV1LogSd);
	}

	if (kernelParameters->isInputVariableSet[kInputDistributionIndexQ])
	{
		inputVariables[kInputDistributionIndexQ] = kernelParameters->inputVariables[kInputDistributionIndexQ];
	}
	else
	{
		inputVariables[kInputDistributionIndexQ] = UxHwDoubleLognormalDist(kDefaultQLogMean, kDefaultQLogSd);
	}

	if (kernelParameters->isInputVariableSet[kInputDistributionIndexV2])
	{
		inputVariables[kInputDistributionIndexV2] = kernelParameters->inputVariables[kInputDistributionIndexV2];
	}
	else
	{
		inputVariables[kInputDistributionIndexV2] = UxHwDoubleLognormalDist(kDefaultV2LogMean, kDefaultV2LogSd);
	}

	if (kernelParameters->isInputVariableSet[kInputDistributionIndexKa])
	{
		inputVariables[kInputDistributionIndexKa] = kernelParameters->inputVariables[kInputDistributionIndexKa];
	}
	else
	{
		inputVariables[kInputDistributionIndexKa] = UxHwDoubleLognormalDist(kDefaultKaLogMean, kDefaultKaLogSd);
	}

	return;
}

void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	double *                    inputVariables,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	outputVariables[kOutputDistributionIndexTwocpt] = calculateTwocptConcentrationUxHw(parameters, inputVariables);

	/*
	 *	Keep the single distributional result in `monteCarloOutputSamples[0]`.
	 */
	monteCarloOutputSamples[0] = outputVariables[kOutputDistributionIndexTwocpt];

	return;
}

void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      numberOfMonteCarloIterations,
	double *                    inputVariables,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	outputVariables[kOutputDistributionIndexTwocpt] = calculateTwocptConcentrationMonteCarlo(
		parameters,
		inputVariables,
		monteCarloOutputSamples,
		numberOfMonteCarloIterations
	);

	return;
}
