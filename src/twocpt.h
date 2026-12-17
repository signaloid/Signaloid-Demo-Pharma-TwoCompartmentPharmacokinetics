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
 *
 *	The two-compartment solution in this file follows the Torsten library
 *	(https://github.com/metrumresearchgroup/Torsten), which is distributed
 *	under the following license:
 *
 *	Copyright (c) 2015--2021, Torsten Developers and their Assignees
 *	All rights reserved.
 *
 *	Redistribution and use in source and binary forms, with or without
 *	modification, are permitted provided that the following conditions are
 *	met:
 *
 *	1. Redistributions of source code must retain the above copyright
 *	notice, this list of conditions and the following disclaimer.
 *
 *	2. Redistributions in binary form must reproduce the above copyright
 *	notice, this list of conditions and the following disclaimer in the
 *	documentation and/or other materials provided with the distribution.
 *
 *	3. Neither the name of the copyright holder nor the names of its
 *	contributors may be used to endorse or promote products derived from
 *	this software without specific prior written permission.
 *
 *	THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 *	"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 *	LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
 *	A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
 *	HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
 *	SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
 *	LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
 *	DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
 *	THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 *	(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 *	OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#pragma once

/**
 *	@brief	Compute plasma concentration for a two-compartment oral PK model
 *		using the analytical tri-exponential solution.
 *
 *		The model solves the standard two-compartment first-order absorption
 *		system analytically, avoiding ODE integration. On the Signaloid
 *		platform, all arithmetic on distributional inputs propagates their
 *		distributions automatically. In a native Monte Carlo build, the same
 *		code operates on scalar samples.
 *
 *		The solution follows the analytical two-compartment solver of the
 *		Torsten library (`Pred1_twoCpt`), Copyright (c) 2015--2021, Torsten
 *		Developers and their Assignees, BSD 3-Clause License. See `twocpt.c`.
 *
 *	@param	CL			: Clearance (L/h). Must be positive.
 *	@param	V1			: Central compartment volume (L). Must be positive.
 *	@param	Q			: Inter-compartmental clearance (L/h). Must be positive.
 *	@param	V2			: Peripheral compartment volume (L). Must be positive.
 *	@param	ka			: First-order absorption rate constant (1/h). Must be positive.
 *	@param	dose			: Oral dose amount (mg). Must be positive.
 *	@param	timePoint		: Observation time (h). Must be non-negative.
 *	@param	concentrationOut	: Pointer to store computed plasma concentration (mg/L).
 */
void
twocptAnalyticalSolve(
	double      CL,
	double      V1,
	double      Q,
	double      V2,
	double      ka,
	double      dose,
	double      timePoint,
	double *    concentrationOut);
