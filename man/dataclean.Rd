\name{dataclean}
\alias{dataclean}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
A Capitalized Title (ideally limited to 65 characters)
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
dataclean(datacounts, group)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{datacounts}{
%%     ~~Describe \code{datacounts} here~~
}
  \item{group}{
%%     ~~Describe \code{group} here~~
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
function (datacounts, group) 
{
    samplenum <- length(group$group)
    datacounts = datacounts[rowSums(datacounts > 1) >= floor(samplenum/2), 
        ]
    conditionsmerge <- group
    conditionsmerge$samplenum <- 1:samplenum
    grouped_rows <- split(conditionsmerge, f = conditionsmerge$group)
    group1 <- print(grouped_rows[[1]]$samplenum)
    group2 <- print(grouped_rows[[2]]$samplenum)
    sd1 <- apply(datacounts[, as.numeric(group1)], 1, sd)
    sd2 <- apply(datacounts[, as.numeric(group2)], 1, sd)
    if (length(union(which(sd1 == 0), which(sd2 == 0))) == 0) {
    }
    else {
        datacounts <- datacounts[-union(which(sd1 == 0), which(sd2 == 
            0)), ]
    }
    return(datacounts)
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
