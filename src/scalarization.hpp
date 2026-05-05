#pragma once

#include "parameters.hpp"
#include "solution.hpp"
#include "mcriteria/multicfn.hpp"


/*!
 * \brief scale the weights and remove its decimal part
 * \param mutlicfn the multicfn owning the weights
 * \param scaling_factor the weight scaling factor
 */
void scale_weights(MultiCFN& multicfn, const Double& scaling_factor);


/*!
 * \brief unscale the weights in a multicfn and in its solution
 * \param mutlicfn the multicfn owning the weights
 * \param inv_scaling_factor the inverse of the scaling factor used for the weights
 */
void unscale_weights(MultiCFN& multicfn, const Double& inv_scaling_factor);

/*!
 * \brief unscale the costs of a solution
 * \param solution the solution to update
 * \param inv_scaling_factor the inverse of the scaling fatcor
 */
void unscale_costs(Solution& solution, const Double& inv_scaling_factor);


/*!
 * \brief solve the scalarization (weighted sum) of two cost function networks registered in a cfn combiner with provided weights by calling toulbar2
 * \param parameters the parameters of the dichotomic search
 * \param multicfn the problem containing (at least) the two cost function networks
 * \param solution the solution returned by the solver, contains also the weight for the scalarization
 * \return point the point in the objective space of the solution
 */
bool solve_scalarization(Parameters& parameters, MultiCFN& multicfn, Solution& solution, MultiCFN::Solution* init_sol = nullptr, std::vector<MultiCFN::Solution>* interm_solutions = nullptr);