#include "dichotomy.hpp"
#include "scalarization.hpp"
#include "utils.hpp"
#include "parameters.hpp"

#include "toulbar2lib.hpp"

#include "search/tb2solver.hpp"
#include "core/tb2wcsp.hpp"

#include <algorithm>
#include <sys/times.h>

using namespace std;


/* used for user interruption */
extern bool g_interruption;



//---------------------------------------------------------------------------
Dichotomy::Dichotomy(MultiCFN& multicfn,
Parameters& parameters):
_multicfn(multicfn),
_param(parameters)
{

  interm_solutions = nullptr; 
}

//---------------------------------------------------------------------------
std::vector<std::shared_ptr<Solution>>& Dichotomy::getSolutions() {
  return solutions_output;
}


//---------------------------------------------------------------------------
std::pair<Double, Double> Dichotomy::compute_weights(Point2& costs_left, Point2& costs_right) {

  std::pair<Double, Double> weights;

  weights.first = costs_right.second - costs_left.second;
  weights.second = costs_left.first - costs_right.first;

  return weights;
}

//--------------------------------------------------------------------------------------------
void Dichotomy::bias_search(std::pair<std::pair<Double, Double>, std::pair<Double, Double>>& costs, std::pair<Double, Double>& new_costs, bool& push_left, bool& push_right) {

  cout << endl << endl;
  cout << "left new right: " << endl;
  cout << costs.first << " ; " << new_costs << " ; " << costs.second << endl;
  cout << endl;
  cout << "target costs: " << *(_param.target_costs) << endl;
  cout << endl << endl;

  push_left = true;
  push_right = true;

  if(new_costs.first >= _param.target_costs->first) {
    push_right = false;
  }
  if(costs.first.first >= _param.target_costs->first) {
    push_left = false;
  }

  if(new_costs.second <= _param.target_costs->second) {
    push_left = false;
  }
  if(costs.second.second <= _param.target_costs->second) {
    push_right = false;
  }

}

//--------------------------------------------------------------------------------------------
MultiCFN::Solution& find_closest_solution(vector<pair<Point2, MultiCFN::Solution>>& initial_solutions, Point2& weights) {

  auto closest_it = initial_solutions.end();
  Double closest_val = 0.;  

  for(auto it = initial_solutions.begin(); it != initial_solutions.end(); it ++) {

    Double dot_prod = dot_product(it->first, weights);

    if(closest_it == initial_solutions.end() || fabs(1.-dot_prod) <= fabs(1.-closest_val)) {
      closest_it = it;
      closest_val = dot_prod;
    } 

  } 

  // cout << "closest weight to " << weights << "found: " << closest_it->first << ", dot prod = " << closest_val << endl;

  return closest_it->second;
}

//--------------------------------------------------------------------------------------------
void Dichotomy::addIntermediateSolutions(Solution& new_sol, std::vector<MultiCFN::Solution>* intermediate_solutions) {

  for(size_t ind = 0; ind < intermediate_solutions->size(); ind ++) {

    std::shared_ptr<Solution> sol;
    sol = std::make_unique<Solution>(*dynamic_cast<Solution*>(&new_sol));

    sol->values = (*intermediate_solutions)[ind]; 
    sol->costs = _multicfn.computeSolutionValues(sol->values);

    sol->combined_cost = sol->computeCombinedCost();
    sol->bicriteria_costs = get_bicriteria_costs(sol->costs); 
    solutions_output.push_back(sol);
  }

  intermediate_solutions->clear();

}

//--------------------------------------------------------------------------------------------
void Dichotomy::dichotomy_method() {

  tb2init();

  ToulBar2::verbose = -1;

  ToulBar2::cfn = true;

  if(_param.wrange != nullptr && _param.target_costs != nullptr) {
    cerr << "Error: wrange and target_costs parameters cannot be specified simultaneously" << endl;
    return;
  }

  vector<pair<Point2, MultiCFN::Solution>> initial_solutions;
  if(_param.init_best_sol && _param.initial_sol_file.length() > 0) {
    read_init_solutions(_param.initial_sol_file, initial_solutions);
  }

  std::queue<MultiCFN::Solution*> init_best_sol_pool; // initial solution for the search, see parameter init_best_sol
  init_best_sol = nullptr;

  interm_solutions = nullptr;
  if(_param.store_intermediate_solutions) {
    interm_solutions = std::make_unique<std::vector<MultiCFN::Solution>>();
  }

  std::shared_ptr<Solution> sol1, sol2;
  sol1 = std::make_unique<Solution>();
  sol2 = std::make_unique<Solution>();

  // optional noise
  if(_param.apply_noise) {
    _multicfn.setNoiseActivation(true);
    _multicfn.setNoiseLevel(_param.noise_min, _param.noise_max);
  }

  Double delta = 1e-3;

  Double lambda1 = 1., lambda2 = -1.;

  if(_param.wrange == nullptr) {
    sol1->bicriteria_weights = make_pair(lambda1,-delta);
    sol2->bicriteria_weights = make_pair(delta,lambda2);
  } else {
    sol1->bicriteria_weights = _param.wrange->first;
    sol2->bicriteria_weights = _param.wrange->second;
  }
  normalize(sol1->bicriteria_weights);
  normalize(sol2->bicriteria_weights);

  
  bool res1 = false, res2 = false;

  set_bicriteria_weights(_multicfn, sol1->bicriteria_weights);
  sol1->setWeights(_multicfn);

  cout << "optimizing 1 separately: " << endl;

  if(_param.scale_weights) {
    scale_weights(_multicfn, _param.scaling_factor);
  }
  
  res1 = solve_scalarization(_param, _multicfn, *sol1, nullptr, interm_solutions.get());

  if(_param.scale_weights) { 
    unscale_weights(_multicfn, _param.inv_scaling_factor);
    unscale_costs(*sol1, _param.inv_scaling_factor);
  }
 
  if(_param.store_intermediate_solutions) {
    addIntermediateSolutions(*sol1, interm_solutions.get()); 
  }


  sol1->bicriteria_costs = get_bicriteria_costs(sol1->costs);

  cout << "Optimal point for 1: (" << sol1->bicriteria_costs.first << ", " << sol1->bicriteria_costs.second << ")" << endl;

  // cout << "Optimal point for 1: (" << get<0>(sol1.costs) << ", " << get<1>(sol1.costs) << ", " << get<2>(sol1.costs) << ")" << endl;
  cout << endl << endl;


  set_bicriteria_weights(_multicfn, sol2->bicriteria_weights);
  sol2->setWeights(_multicfn);

  cout << "optimizing 2 separately: " << endl;

  if(_param.scale_weights) {
    scale_weights(_multicfn, _param.scaling_factor);
  } 

  res2 = solve_scalarization(_param, _multicfn, *sol2, nullptr, interm_solutions.get());

  if(_param.scale_weights) {
    unscale_weights(_multicfn, _param.inv_scaling_factor);
    unscale_costs(*sol2, _param.inv_scaling_factor);
  }

  if(_param.store_intermediate_solutions) {
    addIntermediateSolutions(*sol2, interm_solutions.get()); 
  }
  
  sol2->bicriteria_costs = get_bicriteria_costs(sol2->costs);
  // cout << "Optimal point for 2: (" << get<0>(sol2.costs) << ", " << get<1>(sol2.costs) << ", " << get<2>(sol2.costs) << ")" << endl;

  cout << "Optimal point for 2: (" << sol2->bicriteria_costs.first << ", " << sol2->bicriteria_costs.second << ")" << endl;

  cout << endl << endl;

  // if no solution is found for one of the two mono-optimization problem, the search stops
  if(!res1 || !res2) {
    return;
  }
  
  queue<pair<Point2, Point2>> pending;

  // solutions.push_back(std::move(sol1));
  solutions_output.push_back(sol1);

  if(notEqual(sol1->bicriteria_costs, sol2->bicriteria_costs)) {
    pending.push(make_pair(sol1->bicriteria_costs, sol2->bicriteria_costs));
    if(_param.init_best_sol) {
      init_best_sol_pool.push(&sol2->values);
    }
    solutions_output.push_back(sol2);
  }

  unsigned int iter = 0;

  std::shared_ptr<Solution> new_sol;

  while(!pending.empty() && !g_interruption) {

    cout << "pending: " << endl;
    cout << pending.front() << endl;
    cout << " -> " << pending.front().first.first * 2. << ", " << pending.front().second.first*2. << endl;

    iter ++;

    cout << "current number of solutions: " << solutions_output.size() << endl;
    cout << "number of iterations: " << iter << " over " << _param.n_iterations_max << endl;

    if(solutions_output.size() >= _param.n_points_max) {
      break;
    }

    if(iter > _param.n_iterations_max) {
      break;
    }

    pair<Point2,Point2> top = pending.front();
    pending.pop();

    // check the distance between the two points
    // if(distance_sq(make_point2(top.first), make_point2(top.second)) <= dist_threshold_sq) {
    //   cout << "The points are too close, no need to explore with these weights !!" << endl;
    //   continue;
    // }


    // compute the new weights
    lambda1 = top.second.second - top.first.second;
    lambda2 = top.first.first - top.second.first;

    cout << "weights before : " << lambda1 << ", " << lambda2 << endl;

    // check the weights regarding the direction
    if(lambda1 < 0) {
      continue;
    } else if(lambda2 > 0) {
      continue;
    }

    // normalization
    normalize(lambda1, lambda2);   


    cout << "weights : " << lambda1 << ", " << lambda2 << endl;

    /* allocate a new solution */
    new_sol = std::make_unique<Solution>();

    new_sol->bicriteria_weights = make_pair(lambda1,lambda2); // update the weights before solving
    set_bicriteria_weights(_multicfn, new_sol->bicriteria_weights);
    new_sol->setWeights(_multicfn);

    // compute an upper bound
    if(_param.use_tightest_ub) {
      new_sol->upper_bound = _multicfn.getWeight(0) * top.first.first + _multicfn.getWeight(1) * top.first.second;
    } else {
      new_sol->upper_bound = _multicfn.getWeight(0) * top.second.first + _multicfn.getWeight(1) * top.first.second;
    }
        if(_param.scale_weights) {
      new_sol->upper_bound *= _param.scaling_factor;
    } 
 
    // initial solution if used 
    if(_param.init_best_sol == true) { // either using the solution from the previous iteration or an already known good solutio for similar weights
      if(_param.initial_sol_file.length() > 0) {
        init_best_sol = &find_closest_solution(initial_solutions, new_sol->bicriteria_weights);
      } else {
        init_best_sol = init_best_sol_pool.front();
        init_best_sol_pool.pop();
      }
    }

    // weights scaling for multicfn
    if(_param.scale_weights) {  
      scale_weights(_multicfn, _param.scaling_factor);
    }


    // if true, the cost of new_sol is used for a future iteration of the dichotomy method (new weights)
    bool next_iteration = false;

    if(_param.nb_scalarization_runs > 1) {

      // multiple runs of solve_scalarization
      bool res = multiple_scalarization_runs(new_sol.get(), top);

      // if res is true, at least one candidate solution has been found
      next_iteration = res;

    } else {

      // one run of solve_scalarization
      bool res = solve_scalarization(_param, _multicfn, *new_sol, init_best_sol, interm_solutions.get());
 
 
      if(res) {

        if(_param.scale_weights) {
          unscale_costs(*new_sol, _param.inv_scaling_factor); 
        }

        if(_param.store_intermediate_solutions) {
          addIntermediateSolutions(*new_sol, interm_solutions.get()); 
        }

        // recover the bicriteria costs
        new_sol->bicriteria_costs = get_bicriteria_costs(new_sol->costs);

        // solutions are always stored even when the search stops
        solutions_output.push_back(new_sol);

        // if the solution is a candidate, a next iteration is prepared
        next_iteration = check_candidate_solution(new_sol.get(), top);

      }

    }

    // weights unscaling for multicfn
    if(_param.scale_weights) {
      unscale_weights(_multicfn, _param.inv_scaling_factor);
    }

    // note: costs are already extracted from the solution to the multicfn solution in the solve_scalarization method

    if(next_iteration) {
      cout << "new point: " << new_sol->bicriteria_costs << " [ " << new_sol->costs << "]" << endl;
    }

    // cout << "from " << get<0>(top.first) << "," << get<1>(top.first) << "," << get<2>(top.first) << " and " << get<0>(top.second) << "," << get<1>(top.second) << "," << get<2>(top.second) << endl;

    // make sure the point is in-between the points we come from in the pareto front
    
    // cut the search if the point was already encountered
    // auto it = std::find_if(solutions.begin(), solutions.end(), [new_sol, dist_threshold](shared_ptr<Solution>& solution) { return equal(solution->bicriteria_costs, new_sol->bicriteria_costs); });
    // if(it != solutions.end()) {
    //   continue;
    // }

    // make sure the point is not dominated by any already found point
    // auto it2 = find_if(solutions.begin(), solutions.end(), [new_sol, this](shared_ptr<Solution>& sol) { return dominates(sol->bicriteria_costs, new_sol->bicriteria_costs, _param.optim_dir);  } );
    // if(it2 != solutions.end()) {
    //   continue;
    // }

    // ofstream file("points_sofar.txt", ios_base::app);
    // if(file) {
    //   file << get<0>(new_sol.costs) << " " << get<1>(new_sol.costs) << " " << get<2>(new_sol.costs) << " " << new_sol.optimal << endl;
    //   file.close();
    // }


      if(next_iteration) {

      // cut the search if the point is too close to a point already found
      // bool next = true;

      // if(!new_sol.optimal) {
      //   auto it = std::find_if(solutions.begin(), solutions.end(), [new_sol, dist_threshold_sq](Solution& sol) { return distance_sq(sol.bicriteria_costs, new_sol.bicriteria_costs) <= dist_threshold_sq; });
      //   if(it != solutions.end()) {
      //     next = false;
      //   }
      // }

      // if target_costs parameter is specified, make sure the new search zone is not outside of the target search zone
      bool push_left_weights = true, push_right_weights = true;
      if(_param.target_costs != nullptr) {
       bias_search(top, new_sol->bicriteria_costs, push_left_weights, push_right_weights);
      }

      // add two new scalarizations
      if(push_left_weights) {
        pending.push(make_pair(top.first, new_sol->bicriteria_costs));
        if(_param.init_best_sol && _param.initial_sol_file.length() == 0) {
          init_best_sol_pool.push(&new_sol->values);
        }
      }
      if(push_right_weights) {
        pending.push(make_pair(new_sol->bicriteria_costs, top.second));
        if(_param.init_best_sol && _param.initial_sol_file.length() == 0) {
          init_best_sol_pool.push(&new_sol->values); 
        }
      }

    }


  } // main loop
  
  vector<unsigned int> sol_indexes(solutions_output.size());
  for(unsigned int ind = 0; ind < solutions_output.size(); ind ++) {
    sol_indexes[ind] = ind;
  }

  // filter dominated points
  vector<unsigned int> sol_indexes2;
  for(unsigned int ind: sol_indexes) {

    auto it = find_if(sol_indexes.begin()+ind+1, sol_indexes.end(), [ind, this](unsigned int ind2) { return dominates(solutions_output[ind2]->bicriteria_costs, solutions_output[ind]->bicriteria_costs); } );
    
    if(it == sol_indexes.end()) {
      sol_indexes2.push_back(ind);
    }

  }

  sol_indexes = sol_indexes2;

  // optional sorting of the points
  sort(sol_indexes.begin(), sol_indexes.end(), [this](unsigned int& ind1, unsigned int& ind2) { 
    return ( solutions_output[ind1]->bicriteria_costs.first < solutions_output[ind2]->bicriteria_costs.first ) || 
    ( equal( solutions_output[ind1]->bicriteria_costs.first, solutions_output[ind2]->bicriteria_costs.first) && solutions_output[ind1]->bicriteria_costs.second < solutions_output[ind2]->bicriteria_costs.second ); } );

  // not very clean, but done only once
  /*auto temp = solutions_output;
  solutions_output.clear();

  for(unsigned int ind = 0; ind < sol_indexes.size(); ind ++) {
    solutions_output.push_back(std::move(temp[sol_indexes[ind]]));
  }
  */ 
}


//--------------------------------------------------------------------------------------
bool Dichotomy::multiple_scalarization_runs(Solution* new_sol, pair<Point2,Point2> top) {
 
  // returns true if a new candidate solution have been found for the next iteration of the dichotomy search
  // if so, the cost is stored in new_sol

  // new sol is never stored as a new solution

  bool found = false;

  cout << "multiple runs mode" << endl;
  cout << endl << endl;
 
  for(size_t run_ind = 1; run_ind <= _param.nb_scalarization_runs; run_ind ++) {

    if(g_interruption) {
      break;
    }
   
    cout << "run nb " << run_ind << " over " << _param.nb_scalarization_runs << endl;
 
    std::shared_ptr<Solution> run_sol;
    run_sol = std::make_unique<Solution>(*dynamic_cast<Solution*>(new_sol));

    // re-initialize toulbar2 random seed here
    ToulBar2::seed = rand();
    mysrand(ToulBar2::seed);
    cout << "new random seed for toulbar2: " << ToulBar2::seed << endl;


    bool res = solve_scalarization(_param, _multicfn, *run_sol, init_best_sol, interm_solutions.get());

    // weights unscaling
    if(_param.scale_weights) { 
      unscale_costs(*run_sol, _param.inv_scaling_factor);
    }
    
    if(res) {

      // recover the bicriteria costs
      run_sol->bicriteria_costs = get_bicriteria_costs(run_sol->costs);

      if(_param.store_intermediate_solutions) {
        addIntermediateSolutions(*new_sol, interm_solutions.get()); 
      }


      if(check_candidate_solution(run_sol.get(), top)) {

        // the solution is selected for the next iteration only if it is valid and its cost is better
        if(!found || new_sol->combined_cost > run_sol->combined_cost) {
          new_sol->bicriteria_costs = run_sol->bicriteria_costs;
          new_sol->values = run_sol->values;
        }

        found = true; // at least one candidate solution has been found for the next iteration

      }

      // the new solution is always added to the list of solutions computed
      solutions_output.push_back(std::move(run_sol));


    }

  }

  return found;

}

//--------------------------------------------------------------------------------------
bool Dichotomy::check_candidate_solution(Solution* new_sol, std::pair<Point2,Point2> top) {

  // cout << "combined cost: " << new_sol->combined_cost << " vs top: " << top.first << " ; " << top.second << " -> " << top.first.first*new_sol->bicriteria_weights.first+top.first.second*new_sol->bicriteria_weights.second << ", " <<  top.second.first*new_sol->bicriteria_weights.first+top.second.second*new_sol->bicriteria_weights.second <<  endl;

  // check equality
  if(!notEqual(new_sol->bicriteria_costs, top.first) || !notEqual(new_sol->bicriteria_costs, top.second)) {
    // cout << "validity check debug: " << "equality with origin points" << endl;
    return false;
  }

  // check the combined costs
  if(new_sol->combined_cost > top.first.first*new_sol->bicriteria_weights.first+top.first.second*new_sol->bicriteria_weights.second) {
    // cout << "validity check debug: " << "cost too high" << endl;
    return false;
  }

  Point2 negative_weights = make_pair(-new_sol->bicriteria_weights.first, -new_sol->bicriteria_weights.second);

  // check "out of bounds" on the F1 side
  Point2 vec = make_pair(new_sol->bicriteria_costs.first-top.first.first, new_sol->bicriteria_costs.second-top.first.second);
  // cout << "weights: " << new_sol->bicriteria_weights << endl;
  // cout << "vec: " << vec << endl;
  // cout << "dot product: " << dot_product(vec, negative_weights) << endl; 
  if(dot_product(vec, negative_weights) < 0) {
    // cout << "validity check debug: " << "wrong side F1" << endl;
    return false; 
  }

  // check "out of bounds" on the F2 side
  vec = make_pair(new_sol->bicriteria_costs.first-top.second.first, new_sol->bicriteria_costs.second-top.second.second);
  if(dot_product(negative_weights, vec) < 0) {
    // cout << "validity check debug: " << "wrong side F2" << endl;
    return false;
  }
 
  return true; 
}


