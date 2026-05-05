#include "solution.hpp"

//--------------------------------------------------------------------------------------------------------
Solution::Solution():
upper_bound(std::numeric_limits<Double>::infinity())
{

}

//--------------------------------------------------------------------------------------------------------
void Solution::setWeights(MultiCFN& multicfn) {

    weights.resize(multicfn.nbNetworks());
    for(size_t index = 0; index < weights.size(); index ++) {
        weights[index] = multicfn.getWeight(index);
    }

}

//--------------------------------------------------------------------------------------------------------
Double Solution::computeCombinedCost() {
    Double cost = 0.;
    for(size_t index = 0; index < weights.size(); index ++) {
        cost += weights[index]*costs[index];
    }
    return cost;
}

//-------------------------------------------------------------------
Solution::~Solution() {

}

//-------------------------------------------------------------------
void Solution::extract_sequences() {
    vector<pair<int, string>> A, B;
    for(auto& elt: values) {
        if(elt.first[0] == 'A') {
        A.push_back(make_pair(stoi(elt.first.substr(1, elt.first.length()-1)), elt.second));
        } else {
        B.push_back(make_pair(stoi(elt.first.substr(1, elt.first.length()-1)), elt.second));
        }
    }

    sort(A.begin(), A.end(), [](pair<int, string> elt1, pair<int, string> elt2) { return elt1.first < elt2.first; } );
    sort(B.begin(), B.end(), [](pair<int, string> elt1, pair<int, string> elt2) { return elt1.first < elt2.first; } );

    seq_A = "";
    for(auto& elt: A) {
        seq_A += elt.second;
    }

    seq_B = "";
    for(auto& elt: B) {
        seq_B += elt.second;
    }
}

//-------------------------------------------------------------------
// export the solution as a string
std::string Solution::to_string() {

    std::string result;

    // costs
    for(size_t index = 0; index < costs.size(); index ++) {
        result += std::to_string(costs[index]);
        result += " ";
    }

    // weights
    result += std::to_string(bicriteria_weights.first) + " " + std::to_string(bicriteria_weights.second) + " ";

    // sequences A then B
    extract_sequences();

    result += seq_A + " " + seq_B + " ";

    // optimality ?
    result += std::to_string(optimal) + " ";

    // combined cost
    result += std::to_string(combined_cost) + " ";

    // lower bound
    result += std::to_string(lower_bound) + " ";

    // solving time (s)
    result += std::to_string(elapsed_time) + " "; 

    // number of nodes
    result += std::to_string(nbNodes) + " "; 

    // number of backtracks
    result += std::to_string(nbBacktracks); 

    return result;

}
