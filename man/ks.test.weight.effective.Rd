\name{ks.test.weight.effective}
\alias{ks.test.weight.effective}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
A Capitalized Title (ideally limited to 65 characters)
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
ks.test.weight.effective(x, y, ..., alternative = c("two.sided", "less", "greater"), exact = NULL, Param = 1, method = c("noweight", "oneweight", "twoweight"), returncontrol = F, droptie = F)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{x}{
%%     ~~Describe \code{x} here~~
}
  \item{y}{
%%     ~~Describe \code{y} here~~
}
  \item{\dots}{
%%     ~~Describe \code{\dots} here~~
}
  \item{alternative}{
%%     ~~Describe \code{alternative} here~~
}
  \item{exact}{
%%     ~~Describe \code{exact} here~~
}
  \item{Param}{
%%     ~~Describe \code{Param} here~~
}
  \item{method}{
%%     ~~Describe \code{method} here~~
}
  \item{returncontrol}{
%%     ~~Describe \code{returncontrol} here~~
}
  \item{droptie}{
%%     ~~Describe \code{droptie} here~~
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
function (x, y, ..., alternative = c("two.sided", "less", "greater"), 
    exact = NULL, Param = 1, method = c("noweight", "oneweight", 
        "twoweight"), returncontrol = F, droptie = F) 
{
    alternative <- match.arg(alternative)
    DNAME <- deparse(substitute(x))
    x <- x[!is.na(x)]
    n <- length(x)
    if (n < 1L) 
        stop("not enough 'x' data")
    PVAL <- NULL
    method <- match.arg(method)
    if (!is.numeric(x)) 
        stop("'x' must be numeric ")
    if (is.numeric(y)) {
        DNAME <- paste(DNAME, "and", deparse(substitute(y)))
        x <- x[order(x, decreasing = T)]
        y <- y[order(y, decreasing = T)]
        y <- y[!is.na(y)]
        n.x <- as.double(n)
        n.y <- length(y)
        if (n.y < 1L) 
            stop("not enough 'y' data")
        if (is.null(exact)) 
            exact <- (n.x * n.y < 10000)
        METHOD <- "Two-sample Kolmogorov-Smirnov test"
        TIES <- FALSE
        if (method == "noweight") {
            n <- n.x * n.y/(n.x + n.y)
        }
        else if (method == "oneweight") {
            nx <- sum(abs(x))^2/sum(abs(x)^2)
            n <- nx * n.y/(nx + n.y)
        }
        else if (method == "twoweight") {
            nx <- sum(abs(x))^2/sum(abs(x)^2)
            ny <- sum(abs(y))^2/sum(abs(y)^2)
            n <- nx * ny/(nx + ny)
        }
        else break
        ES.norm <- ifelse(alternative == "two.sided", KS.mean.twosides(n), 
            KS.mean.oneside(n))
        w <- c(x, y)
        r1 = abs(x)^Param
        r2 = abs(y)^Param
        N1 = sum(r1)
        N2 = sum(r2)
        rn1 <- numeric(length(w))
        rn2 <- numeric(length(w))
        if (method == "noweight") {
            z <- cumsum(ifelse(order(w, decreasing = T) <= n.x, 
                1/n.x, -1/n.y))
        }
        else if (method == "oneweight") {
            rn1[order(w, decreasing = T) <= length(x)] <- (r1/N1)[seq_len(sum(order(w, 
                decreasing = T) <= length(x)))]
            z = cumsum(ifelse(order(w, decreasing = T) <= n.x, 
                rn1, -1/n.y))
        }
        else if (method == "twoweight") {
            rn1[order(w, decreasing = T) <= length(x)] <- (r1/N1)[seq_len(sum(order(w, 
                decreasing = T) <= length(x)))]
            rn2[order(w, decreasing = T) > length(x)] <- (r2/N2)[seq_len(sum(order(w) > 
                length(x)))]
            z = cumsum(ifelse(order(w, decreasing = T) <= n.x, 
                rn1, -rn2))
        }
        else break
        RES <- z
        max.ES <- max(RES)
        min.ES <- min(RES)
        if (max.ES > -min.ES) {
            ES <- signif(max.ES, digits = 7)
            arg.ES <- which.max(RES)
        }
        else {
            ES <- signif(min.ES, digits = 7)
            arg.ES <- which.min(RES)
        }
        returncontrol && return(list(ES = ES, RES = RES, ES.norm = ES.norm))
        if (length(unique(w)) < (n.x + n.y)) {
            if (exact) {
                warning("cannot compute exact p-value with ties")
                exact <- FALSE
            }
            else warning("p-value will be approximate in the presence of ties")
            if (droptie) {
                z <- z[c(which(diff(sort(w, decreasing = T)) != 
                  0), n.x + n.y)]
            }
            TIES <- TRUE
        }
        STATISTIC <- switch(alternative, two.sided = max(abs(z)), 
            greater = max(z), less = -min(z))
        nm_alternative <- switch(alternative, two.sided = "two-sided", 
            less = "the CDF of x lies below that of y", greater = "the CDF of x lies above that of y")
        if (exact && (alternative == "two.sided") && !TIES) 
            PVAL <- 1 - psmirnov2x(STATISTIC, n.x, n.y)
    }
    else {
        if (!is.numeric(y)) 
            stop("'y' must be numeric ")
    }
    names(STATISTIC) <- switch(alternative, two.sided = "D", 
        greater = "D^+", less = "D^-")
    if (is.null(PVAL)) {
        pkstwo <- function(x, tol = 1e-06) {
            if (is.numeric(x)) 
                x <- as.double(x)
            else stop("argument 'x' must be numeric")
            p <- rep(0, length(x))
            p[is.na(x)] <- NA
            IND <- which(!is.na(x) & (x > 0))
            if (length(IND)) 
                p[IND] <- (1 - pkstwo_safe(x[IND], tol))
            p
        }
        PVAL <- ifelse(alternative == "two.sided", 1 - pkstwo(sqrt(n) * 
            STATISTIC), exp(-2 * n * STATISTIC^2))
    }
    PVAL <- min(1, max(0, PVAL))
    RVAL <- list(statistic = STATISTIC, p.value = PVAL, ES = ES, 
        RES = RES, ES.norm = ES.norm, alternative = nm_alternative, 
        method = METHOD, data.name = DNAME)
    class(RVAL) <- "htest"
    return(RVAL)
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
