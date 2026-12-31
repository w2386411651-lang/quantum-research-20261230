# Exact quantum partial search is not monotone under majorization

Author: RuoyuLiu

Read [the paper](reversal.pdf) for the query model, theorems and verification method. Two transfers from 6 + 6 to 7 + 5 and then 8 + 4 can change the exact query complexity from four to five and back to four. The smallest total size where a majorization reversal occurs is 38.

## Run the checks

Unzip the entire archive. Use Python 3.11 or later with assertions enabled. No external libraries, network access, numerical solvers or quantum hardware are required. From the extracted folder, run

~~~text
python -B check_reversal.py
~~~

The runner checks SHA-256 hashes and runs six verification programs. The full sweep takes longer than checking the small example. To test just the five small certificates and 22 tails, use

~~~text
python -B verify_angle_counterexample.py
~~~

See Section 6 of the paper for the separate checks. The _first program also reconstructs sizes 34 through 37 by closure and checks unit transfers. The _finite program verifies all query thresholds through size 38, using its own data for depths two and three. The _audit program uses a second method for sizes 34 to 38 at depth four. The _address program verifies two integer separation witnesses and the constants in the joint error bound.

Static positive certificates encode a common denominator followed by numerators in the order given by variables(). Negative certificates store consecutive upper triangles, by row, of the dual weights. The checker evaluates the affine matrices at zero and at each unit coordinate. All correctness decisions use exact arithmetic. The decimal displays of the two error bounds are for readability only.

The TeX source is for XeLaTeX. It uses the default text font unless a local Times New Roman font file is available. No fonts or third-party papers are included as separate files.
