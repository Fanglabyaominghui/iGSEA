\name{calculatecor}
\alias{calculatecor}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
A Capitalized Title (ideally limited to 65 characters)
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
calculatecor(A, class.labels, sigma.correction = "GeneCluster")
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{A}{
%%     ~~Describe \code{A} here~~
}
  \item{class.labels}{
%%     ~~Describe \code{class.labels} here~~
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
function (A, class.labels, sigma.correction = "GeneCluster") 
{
    A <- A + 1e-08
    B <- A
    B[is.na(B)] <- 0
    N <- length(A[, 1])
    Ns <- length(A[1, ])
    C <- split(class.labels, class.labels)
    class1.size <- length(C[[1]])
    class2.size <- length(C[[2]])
    class1.index <- seq(1, class1.size, 1)
    class2.index <- seq(class1.size + 1, class1.size + class2.size, 
        1)
    class.labels1 <- rep(0, Ns)
    class.labels2 <- rep(0, Ns)
    class.labels1[class1.index] <- 1
    class.labels2[class2.index] <- 1
    P <- class.labels1
    Gn1 <- sum(P)
    M1 <- B \%*\% P
    M1 <- M1/Gn1
    gc()
    B2 <- B * B
    S1 <- B2 \%*\% P
    S1 <- S1/Gn1 - M1 * M1
    S1 <- sqrt(abs((Gn1/(Gn1 - 1)) * S1))
    gc()
    P <- class.labels2
    Gn2 <- sum(P)
    M2 <- B \%*\% P
    M2 <- M2/Gn2
    gc()
    B2 <- B * B
    S2 <- B2 \%*\% P
    S2 <- S2/Gn2 - M2 * M2
    S2 <- sqrt(abs((Gn2/(Gn2 - 1)) * S2))
    rm(P)
    rm(B2)
    gc()
    if (sigma.correction == "GeneCluster") {
        S2 <- ifelse(0.2 * abs(M2) < S2, S2, 0.2 * abs(M2))
        S2 <- ifelse(S2 == 0, 0.2, S2)
        S1 <- ifelse(0.2 * abs(M1) < S1, S1, 0.2 * abs(M1))
        S1 <- ifelse(S1 == 0, 0.2, S1)
        gc()
    }
    else if (sigma.correction == "New") {
        S1.expected = suppressWarnings(approxfun(lowess(M1, S1, 
            f = 2/3), rule = 2)(M1))
        S2.expected = suppressWarnings(approxfun(lowess(M2, S2, 
            f = 2/3), rule = 2)(M2))
        S1 = ifelse(S1 > S1.expected, S1, S1.expected)
        S2 = ifelse(S2 > S2.expected, S2, S2.expected)
        S1 = ifelse(S1 < 0.01, S1 + 0.2, S1)
        S2 = ifelse(S2 < 0.01, S2 + 0.2, S2)
    }
    else if (sigma.correction == "No") {
        S1 = ifelse(S1 < 0.01, S1 + 0.2, S1)
        S2 = ifelse(S2 < 0.01, S2 + 0.2, S2)
    }
    else {
        stop("sigma.correction just has three options GeneCluster New and No")
    }
    M1 <- M1 - M2
    rm(M2)
    gc()
    S1 <- S1 + S2
    rm(S2)
    gc()
    obs.rnk.matrix <- M1/S1
    gc()
    cor <- obs.rnk.matrix[, 1]
    gene.list <- order(obs.rnk.matrix[, 1], decreasing = T)
    cor.dec <- cor[gene.list]
    return(list(cor.dec = cor.dec, cor = cor, gene.list = gene.list))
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
