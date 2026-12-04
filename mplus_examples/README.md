# Mplus examples for the LSIRM factor representation

This package contains three four-item illustrations:

| File | Response model | Required data file | Response codes |
| --- | --- | --- | --- |
| examples/grm4.inp | Graded response model | grm4.dat | 1, 2, 3 |
| examples/binary4.inp | Binary model | binary4.dat | 0, 1 |
| examples/pcm4.inp | Partial credit model | pcm4.dat | 1, 2, 3 |

Place the required data file in the same examples directory as its input. Each row contains one numeric person ID followed by four responses: pid y1 y2 y3 y4. Use whitespace-separated values, no header, and -999 for missing responses. Data are supplied by the reader.

Open the relevant .inp file in Mplus and run it with its directory as the working directory. Mplus 8.11 was used for the manuscript analyses. These inputs use MLR, a logit link, a primary trait and two coordinate factors, and 15 adaptive standard-integration points per dimension. The examples estimate the primary-trait variance, fix coordinate variances to one, and use item 1 as the orientation anchor.

The shared quadratic coefficient is -gamma/2, where gamma = gamma_rt*gamma_rt. Recovering item positions and baseline thresholds or steps requires gamma > 0. In the PCM input, b12 and b13 label the first item's Mplus step parameters, while tau12 and tau13 label the recovered baseline steps; the convention extends to the other items.

Each input requests TECH1, TECH3, TECH8, confidence intervals, and a factor-score file named grm4_fscores.dat, binary4_fscores.dat, or pcm4_fscores.dat. Mplus also creates its usual output file.

These are illustrative templates, not the 24-item Verbal Aggression analysis inputs or the simulation study's batch scripts. No Mplus estimation was performed during this reorganization. 
