KS.mean.oneside <-
function (N) 
{
    S <- sqrt(pi/2) * erf(sqrt(2 * N))/(2 * sqrt(N)) - exp(-2 * 
        N)
    return(S)
}
KS.mean.twosides <-
function (N) 
{
    S <- 0
    for (k in 0:100) {
        if (k == 0) 
            next
        S <- S + 4 * (-1)^(k) * (0.25 * exp(-2 * k * k * N) - 
            sqrt(2 * pi) * erf(sqrt(2 * N) * k)/(16 * k * sqrt(N)))
    }
    return(2 * S)
}
calculatecor <-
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
    M1 <- B %*% P
    M1 <- M1/Gn1
    gc()
    B2 <- B * B
    S1 <- B2 %*% P
    S1 <- S1/Gn1 - M1 * M1
    S1 <- sqrt(abs((Gn1/(Gn1 - 1)) * S1))
    gc()
    P <- class.labels2
    Gn2 <- sum(P)
    M2 <- B %*% P
    M2 <- M2/Gn2
    gc()
    B2 <- B * B
    S2 <- B2 %*% P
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
dataclean <-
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
drop_gene <-
function (datacounts) 
{
    gene.labels <- rownames(datacounts)
    row_sd <- apply(datacounts, 1, sd)
    drop.g.index <- which(row_sd == 0)
    print(paste("drop", length(drop.g.index), "genes where sd = 0"))
    if (length(drop.g.index) != 0) {
        datacounts <- datacounts[-drop.g.index, ]
        gene.labels <- gene.labels[-drop.g.index]
    }
    return(datacounts)
}
erf <-
function (x) 
2 * stats::pnorm(x * sqrt(2)) - 1
iGSEA <-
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
iGSEA.deseq <-
function (geneMatrix, gene.labels, class.labels, geneset, exact = NULL, 
    Param = 1, method = "twoweight", gs.size.threshold.min = 5, 
    gs.size.threshold.max = 1000, cor.size.threshold = 2, sigma.correction = "GeneCluster", 
    reverse.sign = F, databasefdr = F, droptie = F, datacounts = datacounts, 
    group = group) 
{
    if (gs.size.threshold.min <= 0) 
        warning("geneset should at least have one gene")
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = round(datacounts), 
        colData = group, design = ~group)
    dds <- DESeq2::DESeq(dds)
    DESeq2::resultsNames(dds)
    res <- DESeq2::results(dds)
    res_deseq2 <- as.data.frame(res)
    res_deseq2 <- res_deseq2[res_deseq2$baseMean > 0, ]
    res_deseq2$genes = rownames(res_deseq2)
    cluster.genes <- dplyr::select(
        dplyr::arrange(res_deseq2, dplyr::desc(log2FoldChange)),
        genes, log2FoldChange
    )
    ranks <- tibble::deframe(cluster.genes)
    cor <- ranks
    gene.labels <- names(cor)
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
iGSEA.deseq.stat <-
function (geneMatrix, gene.labels, class.labels, geneset, exact = NULL, 
    Param = 1, method = "twoweight", gs.size.threshold.min = 5, 
    gs.size.threshold.max = 1000, cor.size.threshold = 2, sigma.correction = "GeneCluster", 
    reverse.sign = F, databasefdr = F, droptie = F, datacounts = datacounts, 
    group = group) 
{
    if (gs.size.threshold.min <= 0) 
        warning("geneset should at least have one gene")
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = round(datacounts), 
        colData = group, design = ~group)
    dds <- DESeq2::DESeq(dds)
    DESeq2::resultsNames(dds)
    res <- DESeq2::results(dds)
    res_deseq2 <- as.data.frame(res)
    res_deseq2 <- res_deseq2[res_deseq2$baseMean > 0, ]
    res_deseq2$genes = rownames(res_deseq2)
    cluster.genes <- dplyr::select(
        dplyr::arrange(res_deseq2, dplyr::desc(stat)),
        genes, stat
    )
    ranks <- tibble::deframe(cluster.genes)
    cor <- ranks
    gene.labels <- names(cor)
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
iGSEA.single <-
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
iGSEA.single.parallel <-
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
iGSEA_preranked <-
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
igsea_single_cell <-
function (i, datacounts, gene.labels, geneset, method = "twoweight", 
    Param = 1, min.genes = 200) 
{
    num_genesets <- length(geneset)
    nes_vec <- numeric(num_genesets)
    pval_vec <- numeric(num_genesets)
    sample_expr_raw <- as.numeric(datacounts[, i])
    if (sum(sample_expr_raw > 0) < min.genes) {
        return(list(NES = rep(0, num_genesets), PVAL = rep(1, 
            num_genesets)))
    }
    sample_expr <- sample_expr_raw
    valid_idx <- which(sample_expr > 0)
    set.seed(i)
    sample_expr[valid_idx] <- sample_expr[valid_idx] + stats::runif(length(valid_idx), 
        min = 0, max = 1e-10)
    ordered_idx <- order(sample_expr, decreasing = TRUE)
    gene.list <- sample_expr[ordered_idx]
    names(gene.list) <- gene.labels[ordered_idx]
    gene.list.raw <- sample_expr_raw[ordered_idx]
    abs_gene_list <- abs(gene.list)^Param
    for (j in seq_len(num_genesets)) {
        gs.tags <- geneset[[j]]
        is_target <- names(gene.list) %in% gs.tags
        if (sum(is_target) < 1) {
            nes_vec[j] <- 0
            pval_vec[j] <- 1
            next
        }
        r1 <- abs_gene_list[is_target]
        r2 <- abs_gene_list[!is_target]
        N1 <- sum(r1)
        N2 <- sum(r2)
        if (N1 == 0) {
            nes_vec[j] <- 0
            pval_vec[j] <- 1
            next
        }
        step_vector <- numeric(length(gene.list))
        if (method == "twoweight") {
            step_vector[is_target] <- r1/N1
            step_vector[!is_target] <- if (N2 > 0) 
                -r2/N2
            else 0
        }
        else if (method == "oneweight") {
            step_vector[is_target] <- r1/N1
            step_vector[!is_target] <- -1/length(r2)
        }
        else {
            step_vector[is_target] <- 1/length(r1)
            step_vector[!is_target] <- -1/length(r2)
        }
        RES <- cumsum(step_vector)
        ES <- max(c(0, max(RES)))
        x_raw <- gene.list.raw[is_target]
        sum_x_raw <- sum(abs(x_raw))
        nx <- ifelse(sum_x_raw == 0, 0, (sum_x_raw)^2/sum(abs(x_raw)^2))
        if (nx < 0.99 || ES == 0) {
            nes_vec[j] <- 0
            pval_vec[j] <- 1
        }
        else {
            exp_mean <- KS.mean.oneside(nx)
            nes_vec[j] <- ES/exp_mean
            pval_vec[j] <- min(1, exp(-2 * nx * ES^2))
        }
    }
    list(NES = nes_vec, PVAL = pval_vec)
}
ks.test.weight <-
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
        n <- n.x * n.y/(n.x + n.y)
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
        else stop("Unknown weighting method")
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
ks.test.weight.effective <-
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
        else stop("Unknown weighting method")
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
        else stop("Unknown weighting method")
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
ks.test.weight.effective.SAFE <-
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
        else stop("Unknown weighting method")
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
        else stop("Unknown weighting method")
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
        PVAL <- ifelse(alternative == "two.sided", pkstwo_safe(sqrt(n) * 
            STATISTIC), exp(-2 * n * STATISTIC^2))
    }
    PVAL <- min(1, max(0, PVAL))
    RVAL <- list(statistic = STATISTIC, p.value = PVAL, ES = ES, 
        RES = RES, ES.norm = ES.norm, alternative = nm_alternative, 
        method = METHOD, data.name = DNAME)
    class(RVAL) <- "htest"
    return(RVAL)
}
norm.rnaseq <-
function (x) 
{
    if (max(x) < 50) 
        warning("seem already norm?")
    log2_normalized <- log2(t(t(x)/colSums(x) * 1e+06) + 1)
    return(log2_normalized)
}
pkstwo_safe <-
function (x, tol = 1e-06) 
{
    x <- as.double(x)
    p_values <- numeric(length(x))
    for (i in seq_along(x)) {
        val <- x[i]
        if (is.na(val)) {
            p_values[i] <- NA
        }
        else if (val <= 0) {
            p_values[i] <- 1
        }
        else {
            k <- 1
            sum_val <- 0
            term <- 1
            while (abs(term) > tol * max(abs(sum_val), 1e-09)) {
                term <- 2 * (-1)^(k - 1) * exp(-2 * k^2 * val^2)
                sum_val <- sum_val + term
                k <- k + 1
                if (k > 100) 
                  break
            }
            p_values[i] <- min(max(sum_val, 0), 1)
        }
    }
    return(p_values)
}
pluscode.igsea.single <-
function (datacounts, geneset, method = "twoweight", datatype = "counts") 
{
    if (datatype == "counts") {
        datacounts <- drop_gene(datacounts)
        datacounts <- norm.rnaseq(datacounts)
    }
    message("Running Single Sample iGSEA...")
    res_list <- iGSEA.single(datacounts = datacounts, gene.labels = rownames(datacounts), 
        geneset = geneset, method = method, Param = 1)
    return(res_list)
}
psmirnov2x <-
function (D, m, n) 
{
    ns <- asNamespace("stats")
    if (exists("C_pSmirnov2x", envir = ns, inherits = FALSE)) {
        return(as.numeric(.Call(get("C_pSmirnov2x", envir = ns), 
            D, as.double(m), as.double(n))))
    }
    1 - pkstwo_safe(sqrt(m * n/(m + n)) * D)
}
