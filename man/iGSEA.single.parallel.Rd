\name{iGSEA.single.parallel}
\alias{iGSEA.single.parallel}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
A Capitalized Title (ideally limited to 65 characters)
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
iGSEA.single.parallel(datacounts, gene.labels, geneset, method = "twoweight", Param = 1, mc.cores = 1, min.genes = 200)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{datacounts}{
%%     ~~Describe \code{datacounts} here~~
}
  \item{gene.labels}{
%%     ~~Describe \code{gene.labels} here~~
}
  \item{geneset}{
%%     ~~Describe \code{geneset} here~~
}
  \item{method}{
%%     ~~Describe \code{method} here~~
}
  \item{Param}{
%%     ~~Describe \code{Param} here~~
}
  \item{mc.cores}{
%%     ~~Describe \code{mc.cores} here~~
}
  \item{min.genes}{
%%     ~~Describe \code{min.genes} here~~
}
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
%%  ~Describe the value returned
%%  If it is a LIST, use
%%  \item{comp1 }{Description of 'comp1'}
%%  \item{comp2 }{Description of 'comp2'}
%% ...
}
\references{
%% ~put references to the literature/web site here ~
}
\author{
%%  ~~who you are~~
}
\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}
\examples{
##---- Should be DIRECTLY executable !! ----
##-- ==>  Define data, use random,
##--	or standard data sets, see data().

## The function is currently defined as
function (datacounts, gene.labels, geneset, method = "twoweight", 
    Param = 1, mc.cores = 1, min.genes = 200) 
{
    num_spots <- ncol(datacounts)
    X <- seq_len(num_spots)
    mc.cores <- max(1L, as.integer(mc.cores))
    res_list <- if (mc.cores > 1L && .Platform$OS.type == "windows") {
        cl <- parallel::makeCluster(mc.cores)
        on.exit(parallel::stopCluster(cl), add = TRUE)
        parallel::parLapply(cl, X, igsea_single_cell, datacounts = datacounts, 
            gene.labels = gene.labels, geneset = geneset, method = method, 
            Param = Param, min.genes = min.genes)
    }
    else if (mc.cores > 1L) {
        parallel::mclapply(X, igsea_single_cell, datacounts = datacounts, 
            gene.labels = gene.labels, geneset = geneset, method = method, 
            Param = Param, min.genes = min.genes, mc.cores = mc.cores)
    }
    else {
        lapply(X, igsea_single_cell, datacounts = datacounts, 
            gene.labels = gene.labels, geneset = geneset, method = method, 
            Param = Param, min.genes = min.genes)
    }
    nes_matrix <- do.call(cbind, lapply(res_list, .subset2, "NES"))
    pval_matrix <- do.call(cbind, lapply(res_list, .subset2, 
        "PVAL"))
    rownames(nes_matrix) <- rownames(pval_matrix) <- names(geneset)
    colnames(nes_matrix) <- colnames(pval_matrix) <- colnames(datacounts)
    list(NES = nes_matrix, PVAL = pval_matrix)
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
% \keyword{ ~kwd1 }
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
% \concept{ ~cpt1 }
% \concept{ ~cpt2 }
% Use only one concept per line.
