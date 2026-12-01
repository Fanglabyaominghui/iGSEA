\name{iGSEA.single}
\alias{iGSEA.single}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
A Capitalized Title (ideally limited to 65 characters)
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
iGSEA.single(datacounts, gene.labels, geneset, method = "twoweight", alternative = "two.sided", Param = 1, sigma.correction = "GeneCluster")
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
  \item{alternative}{
%%     ~~Describe \code{alternative} here~~
}
  \item{Param}{
%%     ~~Describe \code{Param} here~~
}
  \item{sigma.correction}{
%%     ~~Describe \code{sigma.correction} here~~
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
    alternative = "two.sided", Param = 1, sigma.correction = "GeneCluster") 
{
    nes_matrix <- matrix(NA, nrow = length(geneset), ncol = ncol(datacounts))
    rownames(nes_matrix) <- names(geneset)
    colnames(nes_matrix) <- colnames(datacounts)
    pval_matrix <- matrix(NA, nrow = length(geneset), ncol = ncol(datacounts))
    rownames(pval_matrix) <- names(geneset)
    colnames(pval_matrix) <- colnames(datacounts)
    for (i in 1:ncol(datacounts)) {
        sample_expr_raw <- datacounts[, i]
        set.seed(i)
        noise <- runif(length(sample_expr_raw), min = 0, max = 1e-10)
        sample_expr <- sample_expr_raw + 1e-04 + noise
        gene.list <- sample_expr
        names(gene.list) <- gene.labels
        ordered_idx <- order(gene.list, decreasing = TRUE)
        gene.list <- gene.list[ordered_idx]
        gene.list.raw <- sample_expr_raw
        names(gene.list.raw) <- gene.labels
        gene.list.raw <- gene.list.raw[ordered_idx]
        for (j in 1:length(geneset)) {
            gs.tags <- geneset[[j]]
            existing.set <- is.element(gs.tags, names(gene.list))
            set.size <- length(existing.set[existing.set == T])
            if (set.size < 5) 
                next
            tag.indicator <- sign(match(names(gene.list), gs.tags, 
                nomatch = 0))
            x <- gene.list[tag.indicator == 1]
            y <- gene.list[tag.indicator == 0]
            res <- ks.test.weight.effective.SAFE(x, y, method = method, 
                alternative = alternative, Param = Param)
            x_raw <- gene.list.raw[tag.indicator == 1]
            x_raw[x_raw < 1e-06] <- 0
            sum_x_raw <- sum(abs(x_raw))
            if (sum_x_raw == 0) {
                nx <- 0
            }
            else {
                nx <- (sum_x_raw)^2/sum(abs(x_raw)^2)
            }
            if (nx < 1) {
                nes_matrix[j, i] <- 0
                pval_matrix[j, i] <- 1
            }
            else {
                if (alternative == "two.sided") {
                  exp_mean <- KS.mean.twosides(nx)
                }
                else {
                  exp_mean <- KS.mean.oneside(nx)
                }
                nes_matrix[j, i] <- res$ES/exp_mean
                corrected_p <- exp(-2 * nx * (res$ES)^2)
                pval_matrix[j, i] <- min(1, corrected_p)
            }
        }
    }
    return(list(NES = nes_matrix, PVAL = pval_matrix))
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
