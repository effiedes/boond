/**
 * \file parameters.hpp
 * \brief A list of parameters for the approximation algorithms of the efficient solutions
 */

#pragma once

#include <utility>
#include "toulbar2lib.hpp"


/*!
 * \struct Parameters
 * \brief list of parameters for the different methods
 */
struct Parameters {

  public:

    /*!
     * \brief type of solver in toulbar2 to use
     */
    enum Solver { HBFS, VNS, PILS};

    /*!
     * \brief size of the problem to solve
     */
    enum InstanceSize {Instance_Small, Instance_Medium, Instance_Large};

  public:

    Parameters():
    solver(Solver::HBFS),
    wrange(nullptr),
    target_costs(nullptr),
    instance_size(Instance_Small),

    n_points_max(std::numeric_limits<unsigned int>::max()),
    n_iterations_max(1000),
    timeout(60),

    scale_weights(true),
    scaling_factor(1e3),
    inv_scaling_factor(1./1e3),

    init_best_sol(false),
    initial_sol_file(""),

    use_tightest_ub(true),

    diversity(false),
    div_nb(10),
    div_dist(6),

    nb_pils_runs(10),

    nb_scalarization_runs(1),

    nb_vns_restart(5),

    store_intermediate_solutions(false),

    apply_noise(false),
    noise_min(0.),
    noise_max(0.1)
    {

    }

  public:

    //! the solver used for solving the scalarization, default is HBFS
    Solver solver;

    //! optional range for the weights to explored, expressed as angles
    std::pair<std::pair<Double,Double>, std::pair<Double,Double>>* wrange;

    //! optional costs thresholds to add bias to the dichotomic search
    std::pair<Double,Double>* target_costs;

    //! size of the instance, default is Instance_Small
    InstanceSize instance_size;

    //! maximum number of points to compute, default is std::numeric_limits<unsigned int>::max()
    unsigned int n_points_max;
    //! maximum number of iterations for the dichotomic method
    unsigned int n_iterations_max;

    //! timeout in seconds, default is 60
    int timeout;

    //! true if the weights must be scaled or not, default is true
    bool scale_weights;

    Double scaling_factor; //!< the scaling rate when weights are scaled, default is 1e3
    Double inv_scaling_factor; //!< inverse of the scaling factor, default is 1./1e3

    //! when true, each scalarization is initialized with one of the solution from which the weights is computed, default is false
    bool init_best_sol;
    
    string initial_sol_file; //!< a file containing solutions to be used as initialization of a scalarization
    bool use_tightest_ub; //!< if true, the upper bound is set to the convex envelop between two points, otherwise it is set to the corner of the undominated triangle to look for non supported solutions, default is true 

    //! if true, the diversity capabilities of toulbar2 are used to saerch for diverse solutions close to optimum, default is false
    bool diversity;
    size_t div_nb; //!< number of diverse solutions to compute 
    size_t div_dist; //!< minimum hamming distance between the diverse solutions
    std::string weights_list_file; //!< name of a solution file containing the weights

    //! number of runs for the pils method from toulbar2, default is 10
    unsigned int nb_pils_runs;

    //! number of time a scalarization is solved (with randomization) for given weights, default is 1
    unsigned int nb_scalarization_runs;

    //! number of restart for the vns method from toulbar2, default is 5
    unsigned int nb_vns_restart;
  
    //! if true, the intermediate solutions are returned by the solving method, default is false
    bool store_intermediate_solutions; 

    //! if true, noise is applied to the costs (to search for multiple solutions from the same weights), default is false
    bool apply_noise;
    Double noise_min; //!< min value of the noise level, default is 0.
    Double noise_max; //!< max value of the noise level, default is 0.1
};





