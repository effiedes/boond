#include "diversity.hpp"
#include "scalarization.hpp"
#include "mcriteria/multicfn.hpp"
#include "core/tb2wcsp.hpp"

#include <sys/times.h>

using namespace std;

/* used for user interruption */
extern bool g_interruption;

//---------------------------------------------------------------------
void compute_mcfn_solution(WeightedCSP* wcsp, std::vector<Value>& tb2_sol, MultiCFN::Solution& mcfn_sol) {

  for(size_t var_ind = 0; var_ind < tb2_sol.size(); var_ind ++) {
    string var_name = wcsp->getName(var_ind);
    string val_name = wcsp->getValueName(var_ind, tb2_sol[var_ind]);
    mcfn_sol.insert(std::make_pair(var_name, val_name));
  }

}

//---------------------------------------------------------------------
void read_solutions(string sol_fname, std::vector<MultiCFN::Solution>& solutions) {

  ifstream file(sol_fname);

  if(!file) {
    cout << "cannot read the solutions file!" << endl;
    return;
  }

  string line;
  while(std::getline(file, line)) {
    // cout << line << endl;
    istringstream iss(line);

    solutions.push_back(MultiCFN::Solution());

    string token;
    while(iss >> token) {
      size_t ind = token.find('=');
      if(ind != string::npos) {
        solutions.back()[token.substr(0, ind)] = token.substr(ind+1); 
      }
    }
    
  } 

}

//---------------------------------------------------------------------
void compute_diverse_solutions(MultiCFN& multicfn,
Parameters& parameters,
std::pair<Double, Double> weights,
std::vector<std::shared_ptr<Solution>>& solutions_output) {

  cout << "current weights: " << weights << endl;

  set_bicriteria_weights(multicfn, weights);

  if(parameters.scale_weights) {
    scale_weights(multicfn, parameters.scaling_factor);
  }

  // solving the instance
  cout << "diversity computation from weights: " << std::setprecision(6) << weights << endl;

  cout << "weights scaled: (";
  for(unsigned int index = 0; index < multicfn.nbNetworks(); index ++) {
    cout << multicfn.getWeight(index);
    if(index < multicfn.nbNetworks()-1) {
      cout << ", ";
    } 
  }
  cout << ")" << endl;

  tb2init();
  initCosts();


  ToulBar2::verbose = 0;
  ToulBar2::vac = 1;
  //ToulBar2::pils_cmd = "10";
  ToulBar2::weightedTightness = 2;
  ToulBar2::dichotomicBranching = 0;
  
  // diverse solutions:
  ToulBar2::divBound = parameters.div_dist;
  ToulBar2::allSolutions = parameters.div_nb; 
  ToulBar2::divNbSol = ToulBar2::allSolutions; // default parameter 
  ToulBar2::divMethod = 3;

  ToulBar2::writeSolution = 3;
  string tb2sol_fname = "diverse_solutions.txt";
  ToulBar2::solutionFile = fopen(tb2sol_fname.c_str(), "w");

 
  tb2checkOptions(); 


  WeightedCSPSolver* solver = WeightedCSPSolver::makeWeightedCSPSolver(MAX_COST);
  

  WeightedCSP* wcsp = solver->getWCSP();
  multicfn.makeWeightedCSP(wcsp);

  wcsp->initDivVariables();

  // debug
  //ofstream file("test_diversity.cfn");
  //wcsp->dump_CFN(file);  
  //file.close();
  

  cout << "n variables in the final wcsp: " << wcsp->numberOfVariables() << ", " << wcsp->numberOfConstraints() << endl;

  wcsp->sortConstraints();

  vector<Double> sol_values;

  bool res = false;

  ToulBar2::startCpuTime = cpuTime();

  timer(parameters.timeout);

  // solution.optimal = false;

  try {

    struct tms t_start, t_end;

    if(times(&t_start) < 0) {
      cerr << "error while accessing execution time" << endl;
    }

    res = solver->solve();

    if(times(&t_end) < 0) {
      cerr << "error while accessing execution time" << endl;
    }
    if(res) {

      cout << "solutions found" << endl;

      vector<MultiCFN::Solution> mcfn_sol; 
      read_solutions(tb2sol_fname, mcfn_sol);
      for(size_t sol_ind = 0; sol_ind < mcfn_sol.size(); sol_ind ++) {
        
        std::shared_ptr<Solution> solution;
        solution = std::make_unique<Solution>();

        solution->values = mcfn_sol[sol_ind];
        solution->optimal = !ToulBar2::limited;
        solution->elapsed_time = (double)(t_end.tms_utime-t_start.tms_utime)/sysconf(_SC_CLK_TCK);
        solution->nbNodes = solver->getNbNodes();
        solution->nbBacktracks = solver->getNbBacktracks();

        solution->costs = multicfn.computeSolutionValues(solution->values);
        solution->bicriteria_costs = get_bicriteria_costs(solution->costs);  
       
        solution->setWeights(multicfn);
        solution->bicriteria_weights = weights;
        solution->combined_cost = solution->computeCombinedCost();
        solution->lower_bound = solver->getDDualBound();

        cout << "new sol lb ub: " << solution->lower_bound << ", " << solution->combined_cost << endl;

        if(parameters.scale_weights) {
          unscale_costs(*solution, parameters.inv_scaling_factor);
        }

        solutions_output.push_back(solution);
 
      } 

    } else {
      cout << "no solution !!!" << endl;
    }

  } catch(const TimeOut& ex) {
    cout << "exeption" << endl;
  }

  timerStop();

  fclose(ToulBar2::solutionFile);

  delete solver;

}

//-----------------------------------------------------------------
void run_diversity(MultiCFN& multicfn,
Parameters& parameters,
std::vector<std::shared_ptr<Solution>>& solutions_output) {

  vector<Point2> weights;
  read_solutions_weights(parameters.weights_list_file, weights);  

  for(auto& w: weights) {
    
    if(g_interruption) {
      break;
    }

    compute_diverse_solutions(multicfn, parameters, w, solutions_output);
  }

}