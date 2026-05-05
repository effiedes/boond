#include "dichotomy.hpp"
#include "diversity.hpp"

#include "core/tb2wcsp.hpp"

#include <iostream>

#include <csignal>

#include <sys/times.h>

using namespace std;

bool g_interruption {};

namespace { volatile std::sig_atomic_t gSignalStatus; }

//----------------------------------------------------
void run_approximation();

//----------------------------------------------------
void signal_handler(int signal) {
  gSignalStatus = signal;
  cout << "User interruption signal received" << endl;
  g_interruption = true;
  timeOut(0); // interrupt toulbar2 if running
}

//----------------------------------------------------
int main(int argc, char* argv[]) {

  cout << "ToulBar2 version: " << ToulBar2::version << endl;

  srand(42);

  ToulBar2::seed = 42;
  mysrand(ToulBar2::seed);
  cout << "random seed: " << ToulBar2::seed << endl;

  // kill -s INT PID to interrupt the program (will still finish the last solution (until timeout))

  // Install a signal handler
  std::signal(SIGINT, signal_handler);

  // user interruption global variable
  g_interruption = false;

  // measure total execution time
  struct tms t_start, t_end;

  if(times(&t_start) < 0) {
    cerr << "error while accessing execution time" << endl;
  }

  // execute the method
  run_approximation();

  if(times(&t_end) < 0) {
    cerr << "error while accessing execution time" << endl;
  } 
  double elapsed_time = (double)(t_end.tms_utime-t_start.tms_utime)/sysconf(_SC_CLK_TCK);
  cout << "total elapsed time: " << elapsed_time << " seconds" << endl;

  return 0;
}

//----------------------------------------------------
void save_solutions(vector<std::shared_ptr<Solution>>& solutions, std::string filename) {
  ofstream sol_file(filename);
  for(auto& sol: solutions) {
    sol_file << sol->to_string() << endl;
  }
  sol_file.close();
}


//----------------------------------------------------
void run_approximation() {

  tb2init();
  initCosts();

  ToulBar2::verbose = 0;
  ToulBar2::cfn = true;

  string instance_AB, instance_AA, instance_BB;

  // effie1 noise small 
  string path = string("instances/");
  instance_AB = path+"AB_rmm_template_171_C6_small_corr_noise_compact.cfn";
  instance_AA = path+"AA_rmm_template_171_C6_small_corr_noise_compact.cfn";
  instance_BB = path+"BB_rmm_template_171_C6_small_corr_noise_compact.cfn";

  string solutions_filename = "solutions.txt";

  cout << "AB: " << instance_AB << endl;
  cout << "AA: " << instance_AA << endl;
  cout << "BB: " << instance_BB << endl;

  MultiCFN multicfn;

  WCSP* wcsp = nullptr;

  /* AB */
  wcsp = dynamic_cast<WCSP*>(WeightedCSP::makeWeightedCSP(MAX_COST));
  wcsp->read_wcsp(instance_AB.c_str());
  multicfn.push_back(wcsp);
  delete wcsp;

  /* AA */
  wcsp = dynamic_cast<WCSP*>(WeightedCSP::makeWeightedCSP(MAX_COST));
  wcsp->read_wcsp(instance_AA.c_str());
  multicfn.push_back(wcsp);
  delete wcsp;

  /* BB */
  wcsp = dynamic_cast<WCSP*>(WeightedCSP::makeWeightedCSP(MAX_COST));
  wcsp->read_wcsp(instance_BB.c_str());
  multicfn.push_back(wcsp);
  delete wcsp;

  Parameters param;

  // HBFS
  param.solver = Parameters::Solver::HBFS;
  param.nb_vns_restart = 10;
  param.timeout = 60;
  
  param.n_iterations_max = 30;
  param.scale_weights = true;
  param.nb_pils_runs = 60;
  
  param.nb_scalarization_runs = 5;
  param.apply_noise = true;

  param.store_intermediate_solutions = true ;/* false ; */

  param.init_best_sol = false;
  // param.initial_sol_file = "solutions.txt";

  param.use_tightest_ub = false;

  if(param.diversity) { // diversity method
    vector<std::shared_ptr<Solution>> solutions;
    run_diversity(multicfn, param, solutions);
    save_solutions(solutions, solutions_filename);
 
  } else { // dichotomy method (optionally VNS + perturbed restart)

    Dichotomy dichotomy(multicfn, param);
    dichotomy.dichotomy_method();
    save_solutions(dichotomy.getSolutions(), solutions_filename);

  }

  cout << "solutions have been saved to " << solutions_filename << endl; 

}


