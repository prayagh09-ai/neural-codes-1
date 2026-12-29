"""neuralcodes: Python code for convexity of combinatorial neural codes.

Accompanies the research paper "Counterexamples to Jeffs' Conjecture on Convex Neural Codes".
One module per mathematical idea:

    topology      simplicial complexes, links, homology, collapse certificates, nerves
    codes         neural codes, the complex Delta(C), trunks, minimal codes, local obstructions
    types         neuron types, type reduction, the 606 apex links of minimal L28 codes
    wheels        partial wheels and sprockets (Ruys de Perez-Matusevich-Shiu)
    convexity     published sufficient conditions for convexity (MIC, Wheels Section 6)
    certificates  the report's new non-convexity certificates (Lemma Z, front obstruction)
    splitcover    the split-cover certificate and the Example 3.22 family
    absorption    the absorption criterion used on the Wheels census
    geometry      exact (rational) checks of convex realizations
    wheel_census  exhaustive count of partial wheels and sprockets (census_io: input/output)
"""
