#pragma once

#include "utils.hpp"

#include "mcriteria/multicfn.hpp"

/*! 
 * \class Solution
 * \brief Data structure that epresents a solution to the bicriteria problem : costs, weights, sequences, optimality, lower bound
 */
class Solution {

    public:

        /*!
         * \brief default constructor
         */
        Solution();

        /*!
         * \brief export the solution as a string
         */
        std::string to_string();

        /*!
         * \brief init the weights from a multicfn
         */
        void setWeights(MultiCFN& multicfn);

        /*!
         * \brief compute the linear combination of the criteria costs
         */
        Double computeCombinedCost();

        /*!
         * \brief extract the amino acid sequences of the chains from the internal solution representation 
         */
        void extract_sequences();

        /*!
         * \brief destructor 
         */
        virtual ~Solution();

    public:
        
        MultiCFN::Solution values; //!< values for each variables in the solution

        std::vector<Double> costs; //!< costs for each criteria (Double)
        std::vector<Double> weights; //!< weights for each criteria

        std::pair<Double, Double> bicriteria_weights; //!< weights used for the optimization of a bicriteria pareto front
        std::pair<Double, Double> bicriteria_costs; //!< bicriteria costs of the solution

        bool optimal; //!< when true, the solution is proven optimal

        Double combined_cost; //!< combined cost returned by the solver (same as the linear combination of the costs)

        Double upper_bound; //!< upper bound on the scalarization given as input (optional, can be infinity)

        Double lower_bound; //!< lower bound on the cost (convex combination of the costs) returned by the solver

        
        std::string seq_A; //!< amino acids sequence A
        std::string seq_B; //!< amino acids sequence B

        // statistics
        double elapsed_time; //!< elapsed_time in seconds
        Long nbNodes; //!< number of nodes in the branch and bound (hbfs only)
        Long nbBacktracks; //!< number of nodes in the branch and bound (hbfs only)

};
