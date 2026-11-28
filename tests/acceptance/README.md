# Acceptance tests (real data, never in CI)

Checks of the whole pipeline against real datasets, run by hand on a
workstation that holds the data. The data stay outside the repository;
F192 is private until publication and never enters it, nor any file
derived from it.

| Dataset | Expected | Milestone |
|---|---|---|
| F192 (ONT R10.4.1, private) | the v3 mitogenome, 15,783 bp | M1 |
| ERR8136047 (*D. kohli*, Illumina WGS) | the *kohli* guide, 15,660 bp | M2 |
| SRR31046669 (*D. orientalis*, PacBio CLR) | the scaffold-1 33.42 Mb copy | M2 |

Each script will take the data location from an environment variable and
skip when it is unset. None exists yet (M0).
