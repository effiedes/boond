/**
 * \file diversity.hpp
 * \brief Functions to compute diverse solutions that are close to the pareto front
 */

#pragma once

#include <memory>
#include "solution.hpp"

/*!
 * \brief solve the scalarizations for a given pair of weights with a diversity constraint: hamming distance between the solutions
 * \param multicfn the multicfn containing the two problems
 * \param param a list of parameters
 * \param weights the weights used for the weighted sum of objectives
 * \param solutions_output the list of solutions returned by the method
 */
void compute_diverse_solutions(MultiCFN& multicfn,
Parameters& param,
std::pair<Double, Double> weights,
std::vector<std::shared_ptr<Solution>>& solutions_output);

/*!
 * \brief run the diversity method for a specified list of weights (from a solution file)
 * \param multicfn the multicfn containing the two problems
 * \param param a list of parameters
 * \param solutions_output the list of solutions returned by the method
 */
void run_diversity(MultiCFN& multicfn,
Parameters& parameters,
std::vector<std::shared_ptr<Solution>>& solutions_output);
