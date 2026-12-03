# Environment

- `environment.yml`: the conda environment (R 4.4, Bioconductor 3.20, Python 3.12) with the versions we used.
- `conda_list.txt`: every package and build that was installed.
- `pip_freeze.txt`: the Python packages as pip sees them.
- `R_sessionInfo.txt`: `sessionInfo()` with every R package the scripts load (written by `scripts/00_session_info.R`).

Two notes for rerunning:

1. **Annotation packages.** The bioconda packages for `org.Hs.eg.db`, `GO.db`, `hgu133a.db`, `hgu133acdf`, `GenomeInfoDbData` and `TCGAbiolinksGUI.data` download their data from bioconductor.org when they are installed. On a normal machine this just works. Our machine could not reach bioconductor.org, so we downloaded the six source packages (Bioconductor 3.20) separately, checked each against the md5 that bioconda pins, and installed them with `R CMD INSTALL`. `msigdbr` likewise downloads its gene-set file on first use; script 09 copies our md5-checked copy into its cache if the file is in `data/raw/reference/`.
2. **preprocessCore.** On CPUs with very large register state (ours had Intel AMX), the bioconda build of `preprocessCore` 1.68.0 fails inside `rma()` with `return code from pthread_create() is 22`. The fix its maintainers document is to build it without threading. We built the same version from source (`R CMD INSTALL --configure-args="--disable-threading"`, source commit `fa0e33e` of github.com/bmbolstad/preprocessCore, which is version 1.68.0). Threading only changes speed, not the numbers.

Seeds: every script that draws random numbers sets the seed 20261202.
