CONDA_NAME="inti_el9"

micromamba env create -p env/$CONDA_NAME --file env/benchmark_env_nobuild.yaml
micromamba activate -p env/$CONDA_NAME

cat << 'EOF' > env/package_install.R
    options(repos = c(CRAN = "https://cloud.r-project.org"))
    Sys.setenv(R_REMOTES_UPGRADE = "never")

    packages_cran <- c(
        blockForest    = "0.2.6",
        ipflasso       = "1.1",
        NMF            = "0.28",
        pec            = "2025.6.24",
        prioritylasso  = "0.3.1",
        r.jive         = "2.4",
        riskRegression = "2025.9.17",
        survAUC        = "1.4.0",
        SurvMetrics    = "0.5.1",
        tensorBSS      = "0.3.9",
        coefplot       = "1.2.9"
    )
    for (p in names(packages_cran)) {
        remotes::install_version(p, version = packages_cran[[p]],
                                 upgrade = "never")
    }

    packages_github <- c(
        "enorthrop/sup.r.jive",
        "vlegoff/IntNMF",
        "vlegoff/benchbatch",
        "vlegoff/survjdr",
        "vlegoff/iClusterPlus"
    )
    devtools::install_github(packages_github, upgrade = "never")

    # ---- pinned mlr3 stack (installed last, in dependency order) ----
    cran_pins <- c(
        bbotk         = "1.8.1"
        mlr3          = "1.3.0",
        mlr3misc      = "0.19.0",
        mlr3measures  = "1.2.0",
        mlr3learners  = "0.14.0",
        mlr3batchmark = "0.2.2",
        mlr3pipelines = "0.10.0",
        mlr3cluster   = "0.1.12",
        mlr3data      = "0.9.0",
        mlr3filters   = "0.9.0",
        mlr3fselect   = "1.5.0",
        mlr3hyperband = "1.0.0",
        mlr3inferr    = "0.2.0",
        mlr3learners  = "0.14.0",
        mlr3mbo       = "0.3.3",
        mlr3tuning    = "1.5.1",
        mlr3tuningspaces = "0.6.0",
        mlr3verse     = "0.3.1",
        mlr3viz       = "0.10.1"
    )
    for (p in names(cran_pins)) {
        remotes::install_version(p, version = cran_pins[[p]],
                                 upgrade = "never")
    }

    remotes::install_github("mlr-org/mlr3proba@v0.8.6",         upgrade = "never")
    remotes::install_github("mlr-org/survdistr@30a9ee6",        upgrade = "never")
    remotes::install_github("mlr-org/mlr3cmprsk@v0.0.1",        upgrade = "never")
    remotes::install_github("mlr-org/mlr3extralearners@v1.3.1", upgrade = "never")

    # ---- fail loudly if anything is off ----
    expected <- c(packages_cran, cran_pins,
                  mlr3proba = "0.8.6",
                  mlr3extralearners = "1.3.1",
                  survdistr = "0.0.1",
                  mlr3cmprsk = "0.0.1")
    for (p in names(expected)) {
        got <- as.character(packageVersion(p))
        if (got != expected[[p]])
            stop(sprintf("%s: expected %s, got %s", p, expected[[p]], got))
    }
EOF

Rscript envpackage_install.R
rm env/package_install.R
