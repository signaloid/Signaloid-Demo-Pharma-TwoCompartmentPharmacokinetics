/*
 *	Copyright (c) 2026, Signaloid.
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

#pragma once

#include <stddef.h>
#include "kernel.h"

/**
 *	@brief	Monte Carlo kernel for the two-compartment plasma concentration. Each iteration draws
 *		fresh inputs through the UxHw compatibility layer, evaluates the model, and stores the
 *		result in `monteCarloOutputSamples`.
 *
 *	@param	parameters			: Pointer to the model parameters.
 *	@param	inputVariables			: Array of size `kInputDistributionIndexMax` used as scratch space.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles to fill.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo iterations to run.
 *	@return	double				: The sample of the last iteration.
 */
double
calculateTwocptConcentrationMonteCarlo(
	const KernelParameters *    parameters,
	double *                    inputVariables,
	double *                    monteCarloOutputSamples,
	size_t                      numberOfMonteCarloIterations);
