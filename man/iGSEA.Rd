\name{iGSEA}
\alias{iGSEA}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
A Capitalized Title (ideally limited to 65 characters)
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
iGSEA(geneMatrix, gene.labels, class.labels, geneset, exact = NULL, Param = 1, method = "twoweight", gs.size.threshold.min = 5, gs.size.threshold.max = 1000, cor.size.threshold = 2, sigma.correction = "GeneCluster", reverse.sign = F, databasefdr = F, droptie = F)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{geneMatrix}{
%%     ~~Describe \code{geneMatrix} here~~
}
  \item{gene.labels}{
%%     ~~Describe \code{gene.labels} here~~
}
  \item{class.labels}{
%%     ~~Describe \code{class.labels} here~~
}
  \item{geneset}{
%%     ~~Describe \code{geneset} here~~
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
  \item{gs.size.threshold.min}{
%%     ~~Describe \code{gs.size.threshold.min} here~~
}
  \item{gs.size.threshold.max}{
%%     ~~Describe \code{gs.size.threshold.max} here~~
}
  \item{cor.size.threshold}{
%%     ~~Describe \code{cor.size.threshold} here~~
}
  \item{sigma.correction}{
%%     ~~Describe \code{sigma.correction} here~~
}
  \item{reverse.sign}{
%%     ~~Describe \code{reverse.sign} here~~
}
  \item{databasefdr}{
%%     ~~Describe \code{databasefdr} here~~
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
function (geneMatrix, gene.labels, class.labels, geneset, exact = NULL, 
    Param = 1, method = "twoweight", gs.size.threshold.min = 5, 
    gs.size.threshold.max = 1000, cor.size.threshold = 2, sigma.correction = "GeneCluster", 
    reverse.sign = F, databasefdr = F, droptie = F) 
{
    if (gs.size.threshold.min <= 0) 
        warning("geneset should at least have one gene")
    cols <- length(geneMatrix[1, ])
    rows <- length(geneMatrix[, 1])
    if (rows < 5000) {
        warning("The number of remaining genes is less than 5,000")
    }
    col.index <- order(class.labels, decreasing = F)
    class.labels <- class.labels[col.index]
    for (j in 1:rows) {
        geneMatrix[j, ] <- geneMatrix[j, col.index]
    }
    max.Ng <- length(geneset)
    gs <- geneset
    drop.gs.index <- vector(mode = "numeric")
    gs.size.org <- vector(length = max.Ng, mode = "numeric")
    gs.size <- vector(length = max.Ng, mode = "numeric")
    for (i in 1:max.Ng) {
        gs.tags <- unlist(strsplit(gs[[i]], "\\t"))
        gs.tags <- unique(gs.tags)
        gs.size.org[i] <- length(gs.tags)
        existing.set <- is.element(gs.tags, gene.labels)
        gs.size[i] <- length(existing.set[existing.set == T])
        gs[[i]] <- c(gs.tags[existing.set])
        if ((gs.size[i] < gs.size.threshold.min) || (gs.size[i] > 
            gs.size.threshold.max)) {
            drop.gs.index <- c(drop.gs.index, i)
        }
    }
    if (length(drop.gs.index) == 0) {
        gs.size.final <- gs.size
    }
    else {
        gs <- gs[-drop.gs.index]
        gs.size.final <- gs.size[-drop.gs.index]
    }
    if (length(gs) != (max.Ng - length(drop.gs.index))) 
        warning("dropping geneset has problem")
    gs.names <- names(gs)
    Ng <- length(gs)
    max.size <- max(gs.size.final)
    min.size <- min(gs.size.final)
    cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
    cor <- cor.result$cor
    indexinf <- is.finite(cor)
    cordrop <- length(cor) - length(indexinf)
    cor <- cor[indexinf]
    gene.labels <- gene.labels[indexinf]
    if (reverse.sign == T) 
        cor <- -cor
    cor.dec <- cor.result$cor.dec
    gene.list <- cor.result$gene.list
    pos.cor <- cor[cor > 0]
    neg.cor <- cor[cor < 0]
    label.pos.index <- which(cor > 0)
    label.pos <- gene.labels[label.pos.index]
    label.neg.index <- which(cor < 0)
    label.neg <- gene.labels[label.neg.index]
    RES <- matrix(nrow = Ng, ncol = length(cor))
    ES <- vector(length = Ng, mode = "numeric")
    pos.ES <- vector(length = Ng, mode = "numeric")
    pos.p <- vector(length = Ng, mode = "numeric")
    pos.statistic <- vector(length = Ng, mode = "numeric")
    pos.RES <- matrix(nrow = Ng, ncol = length(pos.cor))
    neg.ES <- vector(length = Ng, mode = "numeric")
    neg.p <- vector(length = Ng, mode = "numeric")
    neg.statistic <- vector(length = Ng, mode = "numeric")
    neg.RES <- matrix(nrow = Ng, ncol = length(neg.cor))
    pos.ES.noteffective <- vector(length = Ng, mode = "numeric")
    pos.p.noteffective <- vector(length = Ng, mode = "numeric")
    pos.statistic.noteffective <- vector(length = Ng, mode = "numeric")
    pos.RES.noteffective <- matrix(nrow = Ng, ncol = length(pos.cor))
    neg.ES.noteffective <- vector(length = Ng, mode = "numeric")
    neg.p.noteffective <- vector(length = Ng, mode = "numeric")
    neg.statistic.noteffective <- vector(length = Ng, mode = "numeric")
    neg.RES.noteffective <- matrix(nrow = Ng, ncol = length(neg.cor))
    ES.norm.noteffective <- vector(length = Ng, mode = "numeric")
    ES.norm.n.noteffective <- vector(length = Ng, mode = "numeric")
    ES.norm.p.noteffective <- vector(length = Ng, mode = "numeric")
    ES.norm <- vector(length = Ng, mode = "numeric")
    ES.norm.n <- vector(length = Ng, mode = "numeric")
    ES.norm.p <- vector(length = Ng, mode = "numeric")
    pos.size <- vector(length = Ng, mode = "numeric")
    neg.size <- vector(length = Ng, mode = "numeric")
    for (i in 1:Ng) {
        print(paste("Computing ks test:", i, sep = ""))
        gene.set <- gs[[i]]
        gene.set.index <- match(gene.set, gene.labels)
        gene.set.index <- unique(na.omit(gene.set.index))
        if (length(gene.set.index) != (gs.size.final[i] - cordrop)) 
            warning(paste("gene number in geneset", i, "cor has problem"))
        gene.set.cor <- cor[gene.set.index]
        if (sum(gene.set.cor != 0) < gs.size.threshold.min) {
            ES[i] <- NA
            RES[i, ] <- NA
        }
        else {
            result <- ks.test.weight.effective(gene.set.cor, 
                cor[-gene.set.index], method = method, Param = Param, 
                alternative = "greater", returncontrol = T, droptie = droptie)
            ES.norm.noteffective[i] <- KS.mean.twosides(length(gene.set.cor) * 
                length(cor[-gene.set.index])/(length(gene.set.cor) + 
                length(cor[-gene.set.index])))
            ES.norm[i] <- result$ES.norm
            ES[i] <- result$ES
            RES[i, ] <- result$RES
        }
        pos.corsub <- gene.set.cor[gene.set.cor > 0]
        pos.size[i] <- length(pos.corsub)
        if (length(pos.corsub) < cor.size.threshold) {
            pos.statistic[i] <- NA
            pos.p[i] <- NA
            pos.RES[i, ] <- NA
            pos.ES[i] <- NA
        }
        else {
            label.subindex <- which(cor[gene.set.index] > 0)
            sublabel <- (gene.labels[gene.set.index])[label.subindex]
            index <- match(sublabel, label.pos)
            pos.result.noteffective <- ks.test.weight(pos.corsub, 
                pos.cor[-index], method = method, Param = Param, 
                alternative = "greater", droptie = droptie)
            pos.statistic.noteffective[i] <- pos.result.noteffective$statistic
            pos.p.noteffective[i] <- pos.result.noteffective$p.value
            pos.RES.noteffective[i, ] <- pos.result.noteffective$RES
            pos.ES.noteffective[i] <- pos.result.noteffective$ES
            ES.norm.p.noteffective[i] <- pos.result.noteffective$ES.norm
            if (KS.mean.oneside(length(pos.corsub) * length(pos.cor[-index])/(length(pos.corsub) + 
                length(pos.cor[-index]))) != ES.norm.p.noteffective[i]) {
                warning("stop")
                print("stop")
            }
            pos.result <- ks.test.weight.effective(pos.corsub, 
                pos.cor[-index], method = method, Param = Param, 
                alternative = "greater", droptie = droptie)
            pos.statistic[i] <- pos.result$statistic
            pos.p[i] <- pos.result$p.value
            pos.RES[i, ] <- pos.result$RES
            pos.ES[i] <- pos.result$ES
            ES.norm.p[i] <- pos.result$ES.norm
        }
        neg.corsub <- gene.set.cor[gene.set.cor < 0]
        neg.size[i] <- length(neg.corsub)
        if (length(neg.corsub) < cor.size.threshold) {
            neg.statistic[i] <- NA
            neg.p[i] <- NA
            neg.RES[i, ] <- NA
            neg.ES[i] <- NA
        }
        else {
            label.subindex <- which(cor[gene.set.index] < 0)
            sublabel <- (gene.labels[gene.set.index])[label.subindex]
            index <- match(sublabel, label.neg)
            neg.result.noteffective <- ks.test.weight(neg.corsub, 
                neg.cor[setdiff(1:length(neg.cor), index)], method = method, 
                Param = Param, alternative = "less", droptie = droptie)
            neg.statistic.noteffective[i] <- neg.result.noteffective$statistic
            neg.p.noteffective[i] <- neg.result.noteffective$p.value
            neg.RES.noteffective[i, ] <- neg.result.noteffective$RES
            neg.ES.noteffective[i] <- neg.result.noteffective$ES
            ES.norm.n.noteffective[i] <- neg.result.noteffective$ES.norm
            neg.result <- ks.test.weight.effective(neg.corsub, 
                neg.cor[setdiff(1:length(neg.cor), index)], method = method, 
                Param = Param, alternative = "less", droptie = droptie)
            neg.statistic[i] <- neg.result$statistic
            neg.p[i] <- neg.result$p.value
            neg.RES[i, ] <- neg.result$RES
            neg.ES[i] <- neg.result$ES
            ES.norm.n[i] <- neg.result$ES.norm
        }
    }
    N <- length(geneMatrix[, 1])
    Ns <- length(geneMatrix[1, ])
    print(c("Number of genes:", N))
    print(c("Number of Gene Sets:", Ng))
    print(c("Number of samples:", Ns))
    print(c("Original number of Gene Sets:", max.Ng))
    print(c("Maximum gene set size:", max.size))
    print(c("Minimum gene set size:", min.size))
    pos.FDR <- p.adjust(pos.p, method = "fdr")
    report.pos <- data.frame(gs.names, gs.size.final, pos.size, 
        pos.ES, pos.statistic, pos.p, pos.FDR, ES.norm.p, pos.ES.noteffective, 
        pos.statistic.noteffective, pos.p.noteffective, ES.norm.p.noteffective, 
        ES, ES.norm, ES.norm.noteffective)
    names(report.pos) <- c("GS", "SIZE", "pos.size", "pos.ES", 
        "pos.statistic", "p.vals", "FDR", "pos.ES.norm", "pos.ES.noteffective", 
        "pos.statistic.noteffective", "p.vals.noteffective", 
        "pos.ES.norm.noteffective", "ES", "ES.norm", "ES.norm.noteffective")
    neg.FDR <- p.adjust(neg.p, method = "fdr")
    report.neg <- data.frame(gs.names, gs.size.final, neg.size, 
        neg.ES, neg.statistic, neg.p, neg.FDR, ES.norm.n, neg.ES.noteffective, 
        neg.statistic.noteffective, neg.p.noteffective, ES.norm.n.noteffective, 
        ES, ES.norm, ES.norm.noteffective)
    names(report.neg) <- c("GS", "SIZE", "neg.size", "neg.ES", 
        "neg.statistic", "p.vals", "FDR", "neg.ES.norm", "neg.ES.noteffective", 
        "neg.statistic.noteffective", "p.vals.noteffective", 
        "neg.ES.norm.noteffective", "ES", "ES.norm", "ES.norm.noteffective")
    sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), 
        -1, ifelse(is.na(neg.p), 1, ifelse(pos.p < neg.p, 1, 
            -1))))
    report1 <- report.pos[which(sign.p == 1), ]
    report2 <- report.neg[which(sign.p == -1), ]
    report1.rank <- report1[c(order(as.numeric(report1$p.vals), 
        decreasing = F)), ]
    report2.rank <- report2[c(order(as.numeric(report2$p.vals), 
        decreasing = F)), ]
    report.pos <- report.pos[c(order(as.numeric(report.pos$p.vals), 
        decreasing = F)), ]
    report.neg <- report.neg[c(order(as.numeric(report.neg$p.vals), 
        decreasing = F)), ]
    return(list(report1 = report1.rank, report2 = report2.rank, 
        ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg, 
        cor = cor))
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
