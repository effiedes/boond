#pragma once

#include "mcriteria/multicfn.hpp"
#include "parameters.hpp"

/*!
 * \brief type representing a point in the objective space
 */
typedef std::pair<Double, Double> Point2;
typedef std::tuple<Double, Double, Double> Point3;


/*!
 * \brief test if two numbers are equal according to an epsilon value
 * \param left
 * \param right
 * \return true if the two parameters are equal
 */
bool equal(Double left, Double right);

/*!
 * \brief tests if two points are equal or not
 * \param p1
 * \param p2
 * \return true if the two points are not equal to each other
 */
bool notEqual(Point2 p1, Point2 p2);

/*!
 * \brief tests if two points are equal or not
 * \param p1
 * \param p2
 * \return true if the two points are equal to each other
 */
bool equal(Point2 p1, Point2 p2);

/*!
 * \brief tests if two points are equal or not
 * \param p1
 * \param p2
 * \return true if the two points are equal to each other
 */
bool equal(Point3 p1, Point3 p2);

/*!
 * \brief tests if two points are equal or not
 * \param p1
 * \param p2
 * \return true if the two points are not equal to each other
 */
bool notEqual(Point3 p1, Point3 p2);

/*!
 * \brief compare two values according to the optimization direction
 * \param left
 * \param right
 * \param direction the optimization direction
 * \return true if left is strictly better than right
 */
bool betterThan(Double left, Double right);

/*!
 * \brief return true if p1 dominates p2 given an optimization direction
 * \param p1
 * \param p2
 * \param direction the optimization direction
 * \return true if p1 dominates p2
 */
bool dominates(Point2 p1, Point2 p2);

/*!
 * \compute the distance between two points
 * \param p1
 * \param p2
 * \return distance between p1 and p2
 */
Double distance_sq(Point2 p1, Point2 p2);


inline std::ostream & operator<<(std::ostream & Str, Point2& p) { 
  // print something from v to str, e.g: Str << v.getX();
  Str << "(" << p.first << ", " << p.second << ")";
  return Str;
}

inline std::ostream & operator<<(std::ostream & Str, Point3& p) { 
  // print something from v to str, e.g: Str << v.getX();
  Str << "(" << std::get<0>(p) << ", " << std::get<1>(p) << ", " << std::get<2>(p) << ")";
  return Str;
}


/*!
 * \brief print the list of unassigned variables of a wcsp
 */
void printUnassignedVariables(WCSP* wcsp);

/*!
 * \brief initialization of the first solution from which the search is started (toulbar2 only)
 * \param wcsp the wcsp to optimize
 * \param mcfn_sol the initial solution (multicfn solution)
 */
void init_best_solution(WCSP* wcsp, MultiCFN::Solution& mcfn_sol);

/*!
 * \brief create a multiCFN solution from two sequences
 * \param seq_A the first sequence
 * \param seq_B the second sequence
 * \return mcfn_sol the multicfn solution
 */
void create_mcfn_sol(std::string seq_A, std::string seq_B, MultiCFN::Solution& mcfn_sol);

/*!
 * \brief create a multiCFN solution from a list of tb2 values
 * \param wcsp the wcsp associated to the solution
 * \param values the tb2 solution
 * \return mcfn_sol the multicfn solution
 */
void create_mcfn_sol(WCSP* wcsp, std::vector<Value>& values, MultiCFN::Solution& mcfn_sol); 

/*!
 * \brief read the solutions and weights from a file to be used as initial solutions during the search
 * \param filename name of the file
 * \param init_sol the multicfn solutions and the corresponding weights to be used as initial solution
 */
void read_init_solutions(std::string filename, std::vector<std::pair<Point2, MultiCFN::Solution>>& init_sol); 

// read a list of weights from a solution file
void read_solutions_weights(std::string fname, std::vector<Point2>& weights); 


/*!
 * \brief return the dot product between v and w
 * \param v
 * \param w
 * \return v dot w
 */
Double dot_product(Point2 v, Point2 w);

/*!
 * \brief normalize the vector given as input
 */
void normalize(std::pair<Double, Double>& vec);

/*!
 * \brief normalize the vector given as input
 */
void normalize(Double& lambda1, Double& lambda2); 

/*!
 * \brief return the bi-cost of a solution from its vector of (3) costs (multicfn)
 */
Point2 get_bicriteria_costs(const std::vector<Double>& costs);
  
/*!
 * \brief initialize the weights of a multicfn
 * \param multicfn the multicfn to initialize
 * \param weight the pair of weights
 */
void set_bicriteria_weights(MultiCFN& multicfn, std::pair<Double, Double>& weights);