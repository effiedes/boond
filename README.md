## Bi-Objective Optimization for Negative protein Design

This program allows to approximate a pareto front of a bi-objective optimization problem representing a negative protein design.
The problem is given as two cost function networks (cfn files) representing the two objectives to optimize.

![A solution plot of a pareto front approximation](plot.svg)

### Functionalities

* Performs dichotomic search to enumerate supported solutions of the problem
* Approximate the front by varying the weights in case of non optimality proof
* Provide a global lower bound front of the Pareto front

### Dependencies

- Toulbar2

The cost function network solver toulbar2 is necessary to execute the software.
Alternative combinatorial solvers may be wrapped to the program.
[Toulbar2 link](https://github.com/toulbar2/toulbar2)

### Installation

Execution `install.sh` will download the dependences (toulbar2) and compile the program.
Note that some dependencies may be necessary to compute toulbar2.

The program can be tested on the instance provided in the `instance` folder.  


### Execution

Solution files: files are produced at then end of the execution with information about the solutions computed. There is one line per solution with the following information:
E(A,B), E(A,A), E(B,B), the two weights, the sequences corresponding to A and B, an optimality flag (solution is optimal if 1), an upper bound, a lower bound, the solving time (s), number of nodes used by toulbar2 and number of backtracks used by toulbar2 