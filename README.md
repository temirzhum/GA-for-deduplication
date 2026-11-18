# Using genetic algorithm to determine parameters for Rabin fingerprint deduplication

A Python implementation of content-defined data deduplication using Rabin fingerprinting, with a Microbial Genetic Algorithm (GA) to optimize fingerprinting parameters.

The project explores how evolutionary optimization can improve data deduplication by evolving parameters such as polynomial degree, polynomial selection, sliding window size, mask degree, and minimum and maximum chunk sizes.

# Key Features

-Rabin Fingerprinting: Content-defined chunking using polynomial arithmetic over GF(2).
-Data Deduplication: Identifies and stores unique data chunks using hash-based identification.
-Microbial Genetic Algorithm: Evolves Rabin fingerprint parameters through microbial selection, crossover, and mutation.
-Fitness Evaluation: Measures deduplication performance based on storage space reduction.
-File Restoration: Reconstructs original files from their stored chunks.

# Experiments

The algorithm was tested on files containing 30% duplicated data. Experiments explored the impact of different Rabin fingerprint configurations on deduplication efficiency and GA convergence.

The best-performing candidate achieved a fitness score of 7.33614, compared to 0 for the initial randomly generated configuration.

# Technologies

Python
-Genetic Algorithms
-Rabin Fingerprinting
-Polynomial Arithmetic over GF(2)
-Data Deduplication

