# XXIII — audited consolidation (v0.3)

The original phase and Claude's audit are preserved unchanged. Both main and independent implementations were replayed in isolated directories in this consolidation: all 6+7 manifest entries and archived outputs match. The independent analysis uses NetworkX and the C census uses GCC with `unsigned __int128` support.

## Information versus access cost

The 13 bits are the dimension of the dual of the cycle space modulo triangular boundaries, under a uniform prior on 8192 central sign classes. Q12/Q48 and B3 synchronization are standard and not priority claims. Sharing local triangle-flat cycle conclusions reveals zero of those bits. Sharing calibrated edge transports can enable new cycle observables. The cost of a coalition is the number of radius-one closed-ball centers, each exposing its entire induced edge set.

For the 536154 coalitions of sizes 1–7, exactly 312 have observable rank 13, all of size 7. Within that enumerated range, rank 13 is equivalent to covering all 108 edges. This equivalence has NOT been tested for coalitions of sizes 8–24 and is not asserted for arbitrary subsets of edges. Removing any one edge still leaves rank 13. Twenty greedy inclusion-minimal edge subsets have sizes 31–36; 31 is a witnessed sufficient size, not a proof of minimum edge count or optimality of greedy selection. The minimum center count 7 is a theorem for the specified access protocol, not the information dimension or a physical observer count.

The 1152 graph automorphisms partition the 312 minimum coalitions into two orbits of size 288 and 24, represented by (0,1,2,4,7,12,20) and (0,1,2,10,12,20,22) in the lexicographic zero-based ray ordering. Their respective internal degree multisets are (0,0,0,1,1,2,2) and (0,1,1,1,1,1,1).

Read [Claude's independent audit](audits/claude-xxiii/LEEME.md) and its archived outputs. Reproduce in that directory: `python -I gen_data.py`; `gcc -O3 coal.c -o coal && ./coal`; `python -I analisis_xxiii.py`. The original phase main script requires g++ (C++17). No novel physical observation protocol is claimed; common calibration is assumed.
