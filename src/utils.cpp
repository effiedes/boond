#include "utils.hpp"

#include <filesystem>

#include "core/tb2wcsp.hpp"

using namespace std;

static Double bi_epsilon = 1e-6;

//--------------------------------------------------------------------------------------------
bool equal(Double left, Double right) {
  return fabs(left-right) <= bi_epsilon; 
}

//--------------------------------------------------------------------------------------------
bool equal(Point2 p1, Point2 p2) {
  return equal(p1.first,p2.first) && equal(p1.second,p2.second);
}

//--------------------------------------------------------------------------------------------
bool notEqual(Point2 p1, Point2 p2) {
  return !equal(p1,p2);
}

//--------------------------------------------------------------------------------------------
bool equal(Point3 p1, Point3 p2) {
  return equal(get<0>(p1), get<0>(p2)) && equal(get<1>(p1), get<1>(p2)) && equal(get<2>(p1), get<2>(p2));
}

//--------------------------------------------------------------------------------------------
bool notEqual(Point3 p1, Point3 p2) {
  return !equal(p1, p2);
}

//--------------------------------------------------------------------------------------------
bool betterThan(Double left, Double right, bool direction) {
  if(direction) {
    return left < right-bi_epsilon;
  } else {
    return left > right+bi_epsilon;
  }
}

//--------------------------------------------------------------------------------------------
bool dominates(Point2 p1, Point2 p2) {

  int v1 = 0;
  if(betterThan(p1.first, p2.first, true)) {
    v1 = 2;
  } else if(equal(p1.first, p2.first)) {
    v1 = 1;
  }

  int v2 = 0;
  if(betterThan(p1.second, p2.second, false)) {
    v2 = 2;
  } else if(equal(p1.second, p2.second)) {
    v2 = 1;
  }

  return v1+v2 >= 3;
}

//--------------------------------------------------------------------------------------------
Double distance_sq(Point2 p1, Point2 p2) {

  Double res = (p1.first-p2.first)*(p1.first-p2.first);
  res += (p1.second-p2.second)*(p1.second-p2.second);

  return res;
}

//----------------------------------------------------
void printUnassignedVariables(WCSP* wcsp) {

  wcsp->preprocessing();

  cout << "n variables: " << wcsp->numberOfVariables();
  cout << ", n unassigned: " << wcsp->numberOfUnassignedVariables() << endl;

  const int nVar = wcsp->numberOfVariables();

  for(int varInd = 0; varInd < nVar; varInd ++) {
      
      EnumeratedVariable* var = dynamic_cast<EnumeratedVariable*>(wcsp->getVar(varInd));
      string varName = var->getName();
      
      // if(var->assigned()) {
      //   string valName = var->getValueName(var->toIndex(var->getValue()));
      //   cout << varName << "=" << valName << ", ";
      // }

      if(!var->assigned()) {
        cout << varName << ", ";
      }
  }
  cout << endl;

  
}

/*---------------------------------------------------------------------*/
void init_best_solution(WCSP* wcsp, MultiCFN::Solution& mcfn_sol) {

  for(unsigned int var_ind = 0; var_ind < wcsp->numberOfVariables(); var_ind ++) {
    string var_name = wcsp->getName(var_ind);
    string val_name = mcfn_sol[var_name];
    Value val = wcsp->toValue(var_ind, wcsp->toIndex(var_ind, val_name)); 
    wcsp->setBestValue(var_ind, val); // varIndex, value v 
  }

}

/*---------------------------------------------------------------------*/
void create_mcfn_sol(std::string seq_A, std::string seq_B, MultiCFN::Solution& mcfn_sol) {

  assert(seq_A.length() == seq_B.length());

  for(unsigned int ind = 0; ind < seq_A.length(); ind ++) {
    mcfn_sol[string("A") + to_string(ind)] = seq_A.at(ind);
    mcfn_sol[string("B") + to_string(ind)] = seq_B.at(ind);
  }

}

/*---------------------------------------------------------------------*/
void create_mcfn_sol(WCSP* wcsp, std::vector<Value>& values, MultiCFN::Solution& mcfn_sol) {

  // cout << "test mcfn sol conversion" << endl;

  // cout << "n values: " << values.size() << endl;

  for(size_t ind = 0; ind < values.size(); ind ++) {

    auto var = (EnumeratedVariable*)wcsp->getVar(ind);
    
    string var_name = var->getName();
    
    string val_name = var->getValueName(var->toIndex(values[ind]));

    // cout << var_name << " = " << val_name << endl;

    mcfn_sol.insert(make_pair(var_name, val_name));
  } 

  // cout << "end extraction" << endl;

}

/*---------------------------------------------------------------------*/
void read_init_solutions(std::string filename, std::vector<std::pair<Point2, MultiCFN::Solution>>& init_sol) {

  ifstream file(filename);

  assert(file);

  string line;

  while(getline(file, line)) {

    istringstream oss(line);

  // do not read the costs
    for(unsigned int i = 0; i < 3; i ++) {
      oss.ignore(numeric_limits<streamsize>::max(), ' ');
    }

    // weights
    Point2 weights;
    oss >> weights.first;
    oss >> weights.second;

    // sequences
    string seq_A, seq_B;
    oss >> seq_A;
    oss >> seq_B;
    MultiCFN::Solution mcfnsol;
    create_mcfn_sol(seq_A, seq_B, mcfnsol);
    
    init_sol.push_back(make_pair(weights, mcfnsol));

    // cout << weights << ", " << seq_A << ", " << seq_B << endl;
    // cout << line << endl;   
 
    // cout << endl;

  } 
  
  file.close();

}

/*---------------------------------------------------------------------*/
void read_solutions_weights(std::string fname, std::vector<Point2>& weights) {

  ifstream file(fname);

  assert(file);

  string line;

  while(getline(file, line)) {

    istringstream oss(line);

  // do not read the costs
    for(unsigned int i = 0; i < 3; i ++) {
      oss.ignore(numeric_limits<streamsize>::max(), ' ');
    }

    // weights
    Point2 w;
    oss >> w.first;
    oss >> w.second;

    weights.push_back(w);
 
  } 
  
  file.close();



}

/*---------------------------------------------------------------------*/
Double dot_product(Point2 v, Point2 w) {
  return v.first*w.first + v.second*w.second;
}


/*---------------------------------------------------------------------*/
void normalize(std::pair<Double, Double>& vec) {

  Double length = sqrt(vec.first*vec.first+vec.second*vec.second);
  
  vec.first /= length;
  vec.second /= length;
}

/*---------------------------------------------------------------------*/
void normalize(Double& lambda1, Double& lambda2) {

  Double length = sqrt(lambda1*lambda1+lambda2*lambda2);
  lambda1 /= length;
  lambda2 /= length;

}

/*---------------------------------------------------------------------*/
Point2 get_bicriteria_costs(const std::vector<Double>& costs) {
  return make_pair(costs[0], costs[1]+costs[2]);
};
  
/*---------------------------------------------------------------------*/
void set_bicriteria_weights(MultiCFN& multicfn, std::pair<Double, Double>& weights) {
  multicfn.setWeight(0, weights.first);
  multicfn.setWeight(1, weights.second);
  multicfn.setWeight(2, weights.second);
};