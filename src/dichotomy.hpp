/**
 * \file dichotomy.hpp
 * \brief Header for the Dichotomy class
 */

#pragma once

#include "mcriteria/multicfn.hpp"
#include "utils.hpp"
#include "solution.hpp"
#include "parameters.hpp"

#include <memory>

/*! \class Dichotomy
 * \brief
 * Implementation of the dichotomy method: varying weights of the scalarization to enumerate supported solutions of the bi-objective problem 
 */
class Dichotomy {

    public: // public methods

        /*!
         * \brief constructor
         * \param multicfn the problem containing (at least) the two cost function networks
         * \param parameters the set of parameters for the method
         */
        Dichotomy(MultiCFN& multicfn, Parameters& parameters);

        /**
        * \brief compute a list of supported points for a bi-objective cost function network
        */
        void dichotomy_method();

        /*!
         * \brief return the list of solutions computed by the algorithm
         */
        std::vector<std::shared_ptr<Solution>>& getSolutions();


    private: // private methods

        /*!
        * \brief compute a bicriteria weight from two points (min scalarization)
        * \param costs_left the bi-costs with the smaller value on the first criterion
        * \param costs_right the bi-costs with the higher value on the first criterion
        * \return a pair of weights
        */
        std::pair<Double, Double> compute_weights(Point2& costs_left, Point2& costs_right);

        /*!
        * \brief deactivate the search when the next target is outside of the targeted costs 
        * \param costs the costs from which the weights are computed
        * \param new_costs the last pair of costs obtained in the search
        * \param push_left true if the search continues on the left
        * \param push_right true if the search continues on the right
        */
        void bias_search(std::pair<std::pair<Double, Double>, std::pair<Double, Double>>& costs, std::pair<Double, Double>& new_costs, bool& push_left, bool& push_right);

        //--------------------------------------------------------------------------------------------
        bool multiple_scalarization_runs(Solution* new_sol, std::pair<Point2,Point2> top);

        /*!
         * \brief check if a new point can be used as a future iteration of the dichotomy method
         * \param new_sol the new solution considered
         * \param top the origin points of the scalarization
         * \return true if the point can be considered, false otherwise
         */ 
        bool check_candidate_solution(Solution* new_sol, std::pair<Point2,Point2> top);

        //--------------------------------------------------------------------------------------------
        void addIntermediateSolutions(Solution& new_sol, std::vector<MultiCFN::Solution>* intermediate_solutions); 

    private: // private attributes

        MultiCFN& _multicfn; // the multicfn containing the problems

        Parameters& _param; // the list of parameters to run the method

        std::vector<std::shared_ptr<Solution>> solutions_output; // list of solutions of the method

        MultiCFN::Solution* init_best_sol; // initial solution given to the solver if initialization activated
        
        std::shared_ptr<std::vector<MultiCFN::Solution>> interm_solutions; 
};
