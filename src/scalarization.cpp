#include "scalarization.hpp"

#include "core/tb2wcsp.hpp"

#include <sys/times.h>

//---------------------------------------------------------------------------
void scale_weights(MultiCFN& multicfn, const Double& scaling_factor) {
  for(unsigned int cfn_index = 0; cfn_index < multicfn.nbNetworks(); cfn_index ++) {
    multicfn.setWeight(cfn_index, round(multicfn.getWeight(cfn_index)*scaling_factor));
  }
}

//---------------------------------------------------------------------------
void unscale_weights(MultiCFN& multicfn, const Double& inv_scaling_factor) {
  for(unsigned int cfn_index = 0; cfn_index < multicfn.nbNetworks(); cfn_index ++) {
    multicfn.setWeight(cfn_index, multicfn.getWeight(cfn_index)*inv_scaling_factor);
  }
}

//---------------------------------------------------------------------------
void unscale_costs(Solution& solution, const Double& inv_scaling_factor) {
  solution.lower_bound *= inv_scaling_factor;
  solution.combined_cost *= inv_scaling_factor;
}



//---------------------------------------------------------------------------
bool solve_scalarization(Parameters& parameters, MultiCFN& multicfn, Solution& solution, MultiCFN::Solution* init_sol, std::vector<MultiCFN::Solution>* interm_solutions) {

  cout << "current weights: " << std::setprecision(6) << solution.weights << " [" << solution.bicriteria_weights << "]" << endl;

  if(parameters.scale_weights) {
    cout << "weights scaled: (";
    for(unsigned int index = 0; index < multicfn.nbNetworks(); index ++) {
      cout << multicfn.getWeight(index);
      if(index < multicfn.nbNetworks()-1) {
        cout << ", ";
      } 
    }
    cout << ")" << endl;
  }

  tb2init();
  // initCosts();

  ToulBar2::verbose = 0;

  // HBFS is disabled if PILS or VNS methods are selected
  if(parameters.solver != Parameters::HBFS) {
    ToulBar2::hbfs = 0;
    ToulBar2::hbfsGlobalLimit = 0; 
  }

  if(parameters.solver == Parameters::VNS) {
    ToulBar2::searchMethod = VNS;
    ToulBar2::vnsNeighborVarHeur = RANDOMVAR;
  }

  if(parameters.solver == Parameters::HBFS) {
    ToulBar2::vac = 1;
  }

  ToulBar2::pils_cmd = to_string(parameters.nb_pils_runs);

  ToulBar2::weightedTightness = 2;
  ToulBar2::dichotomicBranching = 0;

  bool res = false;

  WeightedCSPSolver* solver = WeightedCSPSolver::makeWeightedCSPSolver(MAX_COST);

  try {

    WeightedCSP* wcsp = solver->getWCSP();
    multicfn.makeWeightedCSP(wcsp);

    if(parameters.init_best_sol && init_sol != nullptr) {
      cout << "initialization of the search with a previous best solution" << endl;
      init_best_solution(dynamic_cast<WCSP*>(wcsp), *init_sol);
    }

    // debug printing
    printUnassignedVariables(dynamic_cast<WCSP*>(wcsp));

    if(solution.upper_bound != std::numeric_limits<Double>::infinity()) {
      wcsp->setUb(wcsp->DoubletoCost(solution.upper_bound));
      cout << "using the upper bound " << wcsp->DoubletoCost(solution.upper_bound) << " for the scalarization" << endl;
      cout << " -> " << solution.upper_bound << " in double" << endl;
    }

    cout << "n variables in the final wcsp: " << wcsp->numberOfVariables() << ", " << wcsp->numberOfConstraints() << endl;

    solver->getWCSP()->sortConstraints();

    vector<Double> sol_values;

    ToulBar2::startCpuTime = cpuTime();

    timer(parameters.timeout);

    solution.optimal = false;

    struct tms t_start, t_end;

    if(times(&t_start) < 0) {
      cerr << "error while accessing execution time" << endl;
    }

    res = solver->solve();

    // special case for vns
    if(!res && parameters.solver == Parameters::VNS && solver->getSolutions().size() > 0) {
      res = true;
    }

    if(times(&t_end) < 0) {
      cerr << "error while accessing execution time" << endl;
    }

    solution.elapsed_time = (double)(t_end.tms_utime-t_start.tms_utime)/sysconf(_SC_CLK_TCK);
    solution.nbNodes = solver->getNbNodes();
    solution.nbBacktracks = solver->getNbBacktracks();

    if(res) {

      cout << "solution found" << endl;

      solution.optimal = !ToulBar2::limited;
      solution.costs = multicfn.getSolutionValues();
      solution.values = multicfn.getSolution();
      solution.combined_cost = solver->getSolutionValue();
      solution.lower_bound = solver->getDDualBound();

      if(parameters.store_intermediate_solutions) {
        cout << "n solutions available in tb2: " << solver->getSolutions().size() << endl;
        for(size_t ind = 0; ind < solver->getSolutions().size(); ind ++) {
          MultiCFN::Solution sol;
          create_mcfn_sol((WCSP*)solver->getWCSP(), solver->getSolutions()[ind].second, sol); 
          if(parameters.store_intermediate_solutions) {
            (*interm_solutions).push_back(sol); 
          }
        }
      }

    } else {
      cout << "no solution !!!" << endl;
      cout << "debug: " << solver->getSolutions().size() << endl;
    }

  } catch(const TimeOut& ex) {
    cout << "exeption" << endl;
  }

  cout << endl << endl;

  timerStop();

  delete solver;

  return res; 

}
