\name{iGSEA_preranked}
\alias{iGSEA_preranked}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
A Capitalized Title (ideally limited to 65 characters)
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
iGSEA_preranked(gene_list, geneset, Param = 1, method = "twoweight", gs.size.threshold.min = 5, gs.size.threshold.max = 1000, cor.size.threshold = 2, reverse.sign = FALSE, droptie = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{gene_list}{
%%     ~~Describe \code{gene_list} here~~
}
  \item{geneset}{
%%     ~~Describe \code{geneset} here~~
}
  \item{Param}{
%%     ~~Describe \code{Param} here~~
}
  \item{method}{
%%     ~~Describe \code{method} here~~
}
  \item{gs.size.threshold.min}{
%%     ~~Describe \code{gs.size.threshold.min} here~~
}
  \item{gs.size.threshold.max}{
%%     ~~Describe \code{gs.size.threshold.max} here~~
}
  \item{cor.size.threshold}{
%%     ~~Describe \code{cor.size.threshold} here~~
}
  \item{reverse.sign}{
%%     ~~Describe \code{reverse.sign} here~~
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
function (gene_list, geneset, Param = 1, method = "twoweight", 
    gs.size.threshold.min = 5, gs.size.threshold.max = 1000, 
    cor.size.threshold = 2, reverse.sign = FALSE, droptie = FALSE) 
{
    if (!is.numeric(gene_list)) {
        stop("`gene_list` must be a numeric vector")
    }
    if (is.null(names(gene_list))) {
        stop("`gene_list` must be named with gene identifiers")
    }
    if (length(geneset) == 0L) {
        stop("`geneset` must contain at least one gene set")
    }
    method <- match.arg(method, c("noweight", "oneweight", "twoweight"))
    is_dup <- duplicated(names(gene_list))
    if (any(is_dup)) {
        gene_list <- gene_list[!is_dup]
    }
    cor <- as.numeric(gene_list)
    gene.labels <- names(gene_list)
    indexinf <- is.finite(cor) & !is.na(gene.labels) & nzchar(gene.labels)
    cor <- cor[indexinf]
    gene.labels <- gene.labels[indexinf]
    if (length(cor) == 0L) {
        stop("No finite ranked genes remain in `gene_list`")
    }
    if (reverse.sign) {
        cor <- -cor
    }
    if (!is.list(geneset)) {
        geneset <- as.list(geneset)
    }
    if (is.null(names(geneset))) {
        names(geneset) <- paste0("GS", seq_along(geneset))
    }
    gs <- geneset
    drop.gs.index <- numeric(0)
    gs.size <- numeric(length(gs))
    for (i in seq_along(gs)) {
        gs.tags <- unique(unlist(strsplit(as.character(gs[[i]]), 
            "\\t"), use.names = FALSE))
        gs.tags <- gs.tags[nzchar(gs.tags)]
        existing.set <- is.element(gs.tags, gene.labels)
        gs.size[i] <- sum(existing.set)
        gs[[i]] <- gs.tags[existing.set]
        if (gs.size[i] < gs.size.threshold.min || gs.size[i] > 
            gs.size.threshold.max) {
            drop.gs.index <- c(drop.gs.index, i)
        }
    }
    if (length(drop.gs.index) > 0) {
        gs <- gs[-drop.gs.index]
        gs.size <- gs.size[-drop.gs.index]
    }
    Ng <- length(gs)
    gs.names <- names(gs)
    if (is.null(gs.names)) {
        gs.names <- character(0)
    }
    pos.cor <- cor[cor > 0]
    neg.cor <- cor[cor < 0]
    label.pos <- gene.labels[cor > 0]
    label.neg <- gene.labels[cor < 0]
    pos.p <- neg.p <- pos.ES <- neg.ES <- pos.ES.norm <- neg.ES.norm <- numeric(Ng)
    for (i in seq_len(Ng)) {
        gene.set.index <- unique(na.omit(match(gs[[i]], gene.labels)))
        gene.set.cor <- cor[gene.set.index]
        pos.corsub <- gene.set.cor[gene.set.cor > 0]
        if (length(pos.corsub) >= cor.size.threshold) {
            pos.labels <- (gene.labels[gene.set.index])[cor[gene.set.index] > 
                0]
            idx <- match(pos.labels, label.pos)
            pos.background <- pos.cor[setdiff(seq_along(pos.cor), 
                idx)]
            if (length(pos.background) > 0L) {
                res <- ks.test.weight.effective(pos.corsub, pos.background, 
                  method = method, Param = Param, alternative = "greater", 
                  droptie = droptie)
                pos.p[i] <- res$p.value
                pos.ES[i] <- res$ES
                pos.ES.norm[i] <- res$ES.norm
            }
            else {
                pos.p[i] <- NA_real_
                pos.ES[i] <- NA_real_
                pos.ES.norm[i] <- NA_real_
            }
        }
        else {
            pos.p[i] <- NA_real_
        }
        neg.corsub <- gene.set.cor[gene.set.cor < 0]
        if (length(neg.corsub) >= cor.size.threshold) {
            neg.labels <- (gene.labels[gene.set.index])[cor[gene.set.index] < 
                0]
            idx <- match(neg.labels, label.neg)
            neg.background <- neg.cor[setdiff(seq_along(neg.cor), 
                idx)]
            if (length(neg.background) > 0L) {
                res <- ks.test.weight.effective(neg.corsub, neg.background, 
                  method = method, Param = Param, alternative = "less", 
                  droptie = droptie)
                neg.p[i] <- res$p.value
                neg.ES[i] <- res$ES
                neg.ES.norm[i] <- res$ES.norm
            }
            else {
                neg.p[i] <- NA_real_
                neg.ES[i] <- NA_real_
                neg.ES.norm[i] <- NA_real_
            }
        }
        else {
            neg.p[i] <- NA_real_
        }
    }
    report.pos <- data.frame(GS = gs.names, pos.ES = pos.ES, 
        p.vals = pos.p, pos.ES.norm = pos.ES.norm, stringsAsFactors = FALSE)
    report.neg <- data.frame(GS = gs.names, neg.ES = neg.ES, 
        p.vals = neg.p, neg.ES.norm = neg.ES.norm, stringsAsFactors = FALSE)
    sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), 
        -1, ifelse(is.na(neg.p), 1, ifelse(pos.p < neg.p, 1, 
            -1))))
    report1 <- report.pos[which(sign.p == 1), , drop = FALSE]
    report2 <- report.neg[which(sign.p == -1), , drop = FALSE]
    report1 <- report1[order(report1$p.vals), , drop = FALSE]
    report2 <- report2[order(report2$p.vals), , drop = FALSE]
    rownames(report1) <- NULL
    rownames(report2) <- NULL
    list(report1 = report1, report2 = report2)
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
