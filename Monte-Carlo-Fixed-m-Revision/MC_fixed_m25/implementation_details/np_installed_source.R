# Installed np version: 0.80.1

# Function: npdeneqtest
function (x = NULL, y = NULL, bw.x = NULL, bw.y = NULL, B = 399, random.seed = 42, ...) 
{
    if (...length()) 
        npRejectLegacyBootstrapCount(names(list(...)), "npdeneqtest")
    if (is.null(x) || is.null(y)) 
        stop(" you must provide x and y data")
    if (!is.data.frame(x) || !is.data.frame(y)) 
        stop(" x and y must be data frames")
    if (!identical(names(data.frame(x)), names(data.frame(y)))) 
        stop(" data frames x and y must have identical variable names")
    if (B < 9) 
        stop(" number of bootstrap replications must be >= 9")
    if (anyNA(x)) 
        x <- stats::na.omit(x)
    if (anyNA(y)) 
        y <- stats::na.omit(y)
    if (nrow(x) < 2L || nrow(y) < 2L) 
        stop("x and y must each contain at least two complete observations")
    support <- .npdeneq_common_support(x, y, list(bw.x, bw.y, if (is.null(bw.x) && is.null(bw.y)) list(...)[["bws"]]))
    x <- support$x
    y <- support$y
    bw.x <- .npdeneq_common_bandwidth(x, y, bw.x, bw.y, ...)
    bw.y <- bw.x
    seed.state <- .np_seed_enter(random.seed)
    on.exit(.np_seed_exit(seed.state, remove_if_absent = TRUE), add = TRUE)
    teststat <- function(x, y, bw.x, bw.y) {
        n1 <- nrow(x)
        n2 <- nrow(y)
        ksum.1 <- .npksum_power12(txdat = x, bws = bw.x, leave.one.out = TRUE, bandwidth.divide = TRUE)
        sum.1 <- sum(ksum.1$ksum)
        sum2.1 <- sum(ksum.1$ksum.power2)
        ksum.2 <- .npksum_power12(txdat = y, bws = bw.y, leave.one.out = TRUE, bandwidth.divide = TRUE)
        sum.2 <- sum(ksum.2$ksum)
        sum2.2 <- sum(ksum.2$ksum.power2)
        ksum.3 <- .npksum_power12(txdat = x, exdat = y, bws = bw.x, leave.one.out = FALSE, bandwidth.divide = TRUE)
        sum.3 <- sum(ksum.3$ksum)
        sum2.3 <- sum(ksum.3$ksum.power2)
        In <- sum.1/(n1 * (n1 - 1)) + sum.2/(n2 * (n2 - 1)) - 2 * sum.3/(as.double(n1) * n2)
        sigma2.n <- 2 * (sum2.1/(n1^2 * (n1 - 1)^2) + sum2.2/(n2^2 * (n2 - 1)^2) + 2 * sum2.3/(n1^2 * 
            n2^2))
        Tn <- In/sqrt(sigma2.n)
        return(list(Tn = Tn, In = In))
    }
    teststat.counted.batch <- function(z, x.count, y.count, bw.x, bw.y, n1, n2) {
        x.count <- as.matrix(x.count)
        y.count <- as.matrix(y.count)
        ksum.x <- npksum(txdat = z, tydat = x.count, exdat = z, bws = bw.x, bandwidth.divide = TRUE)[["ksum", 
            exact = TRUE]]
        dim(ksum.x) <- dim(x.count)
        sum.1 <- colSums(x.count * (ksum.x - as.numeric(self.diagonal.x[["ksum", exact = TRUE]])))
        sum.3 <- colSums(y.count * ksum.x)
        ksum.x2 <- npksum(txdat = z, tydat = x.count, exdat = z, bws = bw.x, kernel.pow = 2, bandwidth.divide = TRUE)[["ksum", 
            exact = TRUE]]
        dim(ksum.x2) <- dim(x.count)
        sum2.1 <- colSums(x.count * (ksum.x2 - as.numeric(self.diagonal.x[["ksum.power2", exact = TRUE]])))
        sum2.3 <- colSums(y.count * ksum.x2)
        ksum.y <- npksum(txdat = z, tydat = y.count, exdat = z, bws = bw.y, bandwidth.divide = TRUE)[["ksum", 
            exact = TRUE]]
        dim(ksum.y) <- dim(y.count)
        sum.2 <- colSums(y.count * (ksum.y - as.numeric(self.diagonal.y[["ksum", exact = TRUE]])))
        ksum.y2 <- npksum(txdat = z, tydat = y.count, exdat = z, bws = bw.y, kernel.pow = 2, bandwidth.divide = TRUE)[["ksum", 
            exact = TRUE]]
        dim(ksum.y2) <- dim(y.count)
        sum2.2 <- colSums(y.count * (ksum.y2 - as.numeric(self.diagonal.y[["ksum.power2", exact = TRUE]])))
        In <- sum.1/(n1 * (n1 - 1)) + sum.2/(n2 * (n2 - 1)) - 2 * sum.3/(as.double(n1) * n2)
        sigma2.n <- 2 * (sum2.1/(n1^2 * (n1 - 1)^2) + sum2.2/(n2^2 * (n2 - 1)^2) + 2 * sum2.3/(n1^2 * 
            n2^2))
        list(Tn = In/sqrt(sigma2.n), In = In)
    }
    compress.bootstrap <- .npdeneq_count_compression_eligible(bw.x) && .npdeneq_count_compression_eligible(bw.y)
    bootstrap.pool <- data.frame(rbind(x, y))
    self.diagonal.x <- self.diagonal.y <- NULL
    if (compress.bootstrap) {
        self.diagonal.x <- .npksum_power12(txdat = bootstrap.pool[1L, , drop = FALSE], bws = bw.x, bandwidth.divide = TRUE)
        self.diagonal.y <- .npksum_power12(txdat = bootstrap.pool[1L, , drop = FALSE], bws = bw.y, bandwidth.divide = TRUE)
    }
    teststat.boot <- function(x, y, bw.x, bw.y) {
        n1 <- nrow(x)
        n2 <- nrow(y)
        z <- bootstrap.pool
        x.index <- sample.int(nrow(z), size = n1, replace = TRUE)
        y.index <- sample.int(nrow(z), size = n2, replace = TRUE)
        x.bootstrap <- data.frame(z[x.index, , drop = FALSE])
        y.bootstrap <- data.frame(z[y.index, , drop = FALSE])
        output.boot <- teststat(x.bootstrap, y.bootstrap, bw.x, bw.y)
        return(list(Tn = output.boot$Tn, In = output.boot$In))
    }
    Tn.vector <- numeric(B)
    In.vector <- numeric(B)
    progress <- .np_progress_begin("Bootstrap replications", total = B, surface = "bootstrap")
    if (compress.bootstrap) {
        pool.n <- nrow(bootstrap.pool)
        n1 <- nrow(x)
        n2 <- nrow(y)
        chunk.size <- .npdeneq_count_chunk_size(pool.n, B)
        for (start in seq.int(1L, B, by = chunk.size)) {
            stopi <- min(B, start + chunk.size - 1L)
            idx <- seq.int(start, stopi)
            x.count <- matrix(0, nrow = pool.n, ncol = length(idx))
            y.count <- matrix(0, nrow = pool.n, ncol = length(idx))
            for (jj in seq_along(idx)) {
                x.count[, jj] <- tabulate(sample.int(pool.n, size = n1, replace = TRUE), nbins = pool.n)
                y.count[, jj] <- tabulate(sample.int(pool.n, size = n2, replace = TRUE), nbins = pool.n)
            }
            output.boot <- teststat.counted.batch(z = bootstrap.pool, x.count = x.count, y.count = y.count, 
                bw.x = bw.x, bw.y = bw.y, n1 = n1, n2 = n2)
            Tn.vector[idx] <- output.boot[["Tn"]]
            In.vector[idx] <- output.boot[["In"]]
            for (i in idx) progress <- .np_progress_step(progress, done = i)
        }
    }
    else {
        for (i in seq_len(B)) {
            output.boot <- teststat.boot(x, y, bw.x, bw.y)
            Tn.vector[i] <- output.boot$Tn
            In.vector[i] <- output.boot$In
            progress <- .np_progress_step(progress, done = i)
        }
    }
    progress <- .np_progress_end(progress)
    output <- .np_progress_activity_run("Computing test statistic", .np_with_compiled_fit_progress("Computing test statistic", 
        max(nrow(x), nrow(y)), expr = teststat(x, y, bw.x, bw.y)))
    Tn.P <- .np_bootstrap_upper_tail_pvalue(Tn.vector, output$Tn)
    In.P <- .np_bootstrap_upper_tail_pvalue(In.vector, output$In)
    .np_seed_exit(seed.state, remove_if_absent = TRUE)
    deneqtest(Tn = output$Tn, In = output$In, Tn.bootstrap = Tn.vector, In.bootstrap = In.vector, Tn.P = Tn.P, 
        In.P = In.P, boot.num = B)
}

# Function: .npdeneq_common_bandwidth
function (x, y, bw.x, bw.y, bandwidth.compute = TRUE, ...) 
{
    if (is.null(bw.x) && is.null(bw.y)) {
        bandwidth.compute <- npValidateScalarLogical(bandwidth.compute, "bandwidth.compute")
        if (!bandwidth.compute) 
            return(.npdeneq_prepare_bandwidth(.npdeneq_select_bandwidth(x, bandwidth.compute = FALSE, 
                ...), x))
        pool <- rbind(x, y)
        pooled <- .npdeneq_prepare_bandwidth(.npdeneq_select_bandwidth(pool, bandwidth.compute = TRUE, 
            ...), pool)
        return(.npdeneq_reference_bandwidth(pooled, nrow(x), nrow(y)))
    }
    if (!is.null(bw.x)) 
        bw.x <- .npdeneq_prepare_bandwidth(bw.x, x)
    if (!is.null(bw.y)) 
        bw.y <- .npdeneq_prepare_bandwidth(bw.y, x)
    if (is.null(bw.x)) 
        return(bw.y)
    if (is.null(bw.y)) 
        return(bw.x)
    if (!identical(.npdeneq_bandwidth_signature(bw.x, x), .npdeneq_bandwidth_signature(bw.y, x))) 
        stop("npdeneqtest requires one common bandwidth and kernel specification; supply only bw.x or bw.y, or equivalent values for both", 
            call. = FALSE)
    bw.x
}

# Function: .npdeneq_select_bandwidth
function (x, bwmethod = "cv.ls", bwtype = c("fixed", "generalized_nn", "adaptive_nn"), ckertype = c("gaussian", 
    "epanechnikov", "uniform", "beta"), ckerbound = c("none", "range", "fixed"), okertype = c("liracine", 
    "wangvanryzin", "racineliyan"), ...) 
{
    bwtype <- match.arg(bwtype)
    ckertype <- match.arg(ckertype)
    ckerbound <- match.arg(ckerbound)
    okertype <- match.arg(okertype)
    .npdeneq_check_kernel(bwtype, ckertype, ckerbound, okertype = okertype, ordered = any(vapply(x, is.ordered, 
        logical(1L))))
    .np_progress_select_bandwidth_enhanced("Computing bandwidths", npudensbw(dat = x, bwmethod = bwmethod, 
        bwtype = bwtype, ckertype = ckertype, ckerbound = ckerbound, okertype = okertype, ...))
}

# Function: .npdeneq_reference_bandwidth
function (bw, n1, n2) 
{
    bw <- .npdeneq_validate_bandwidth(bw)
    kbw <- if (inherits(bw, "kbandwidth")) 
        bw
    else kbandwidth(bw)
    n1 <- as.double(n1)
    n2 <- as.double(n2)
    nH <- 2/(1/n1 + 1/n2)
    ratio <- (n1 + n2)/nH
    exponent <- 1/(2 * kbw[["ckerorder"]] + kbw[["ncon"]])
    adjusted <- kbw[["bw"]]
    continuous <- kbw[["icon"]]
    adjusted[continuous] <- adjusted[continuous] * ratio^exponent
    categorical <- which(!continuous)
    adjusted[categorical] <- adjusted[categorical] * ratio^(2 * exponent)
    upper <- vapply(categorical, function(j) {
        nlev <- kbw[["xdati"]][["all.nlev"]][[j]]
        if (kbw[["iord"]][j]) 
            oMaxL(nlev, kbw[["okertype"]])
        else uMaxL(nlev, kbw[["ukertype"]])
    }, numeric(1L))
    capped <- categorical[adjusted[categorical] > upper]
    if (length(capped)) {
        warning(paste0("npdeneqtest: harmonic-mean bandwidth adjustment reached ", "the categorical kernel upper bound for: ", 
            paste(kbw[["xnames"]][capped], collapse = ", ")), call. = FALSE)
        adjusted[categorical] <- pmin(adjusted[categorical], upper)
    }
    args <- kbw[c("ckertype", "ckerorder", "ckerbound", "ckerlb", "ckerub", "ukertype", "okertype", "xdati", 
        "xnames", "nobs")]
    args$bw <- adjusted
    args$bwtype <- kbw[["type"]]
    if (identical(args$ckertype, "uniform")) 
        args$ckerorder <- NULL
    do.call(kbandwidth.numeric, args)
}

# Function: .np_bootstrap_upper_tail_pvalue
function (bootstrap, observed) 
{
    if (length(observed) != 1L) 
        stop("bootstrap p-value observed statistic must be scalar", call. = FALSE)
    B <- length(bootstrap)
    if (B < 1L) 
        stop("bootstrap p-value requires at least one replication", call. = FALSE)
    mean(bootstrap >= observed)
}

# Function: .npksum_power12
function (bws, txdat = stop("training data 'txdat' missing"), exdat, ...) 
{
    call.args <- list(bws = bws, txdat = txdat)
    if (!missing(exdat)) 
        call.args$exdat <- exdat
    do.call(npksum.default, c(call.args, list(...), list(.np.internal.power12 = TRUE)))
}

# Function: npksum.default
function (bws, txdat = stop("training data 'txdat' missing"), tydat = NULL, exdat = NULL, weights = NULL, 
    bandwidth.divide = FALSE, compute.ocg = FALSE, compute.score = FALSE, kernel.pow = 1, leave.one.out = FALSE, 
    operator = names(ALL_OPERATORS), permutation.operator = names(PERMUTATION_OPERATORS), return.kernel.weights = FALSE, 
    ...) 
{
    .np_reject_native_data(substitute(list(...))[-1L])
    dots <- list(...)
    internal.power12 <- isTRUE(dots$.np.internal.power12)
    dots$.np.internal.power12 <- NULL
    internal.power12.weighted <- isTRUE(dots$.np.internal.power12.weighted)
    dots$.np.internal.power12.weighted <- NULL
    internal.bandwidth.divide.weights <- isTRUE(dots$.np.internal.bandwidth.divide.weights)
    dots$.np.internal.bandwidth.divide.weights <- NULL
    internal.eval.train.index <- dots$.np.internal.eval.train.index
    dots$.np.internal.eval.train.index <- NULL
    internal.fold.geometry <- isTRUE(dots$.np.internal.fold.geometry)
    dots$.np.internal.fold.geometry <- NULL
    internal.fold.train.index <- dots$.np.internal.fold.train.index
    dots$.np.internal.fold.train.index <- NULL
    internal.tree.outer.blas <- isTRUE(dots$.np.internal.tree.outer.blas)
    dots$.np.internal.tree.outer.blas <- NULL
    return.derivative.kernel.weights <- isTRUE(dots$return.derivative.kernel.weights)
    bandwidth.divide <- npValidateScalarLogical(bandwidth.divide, "bandwidth.divide")
    compute.ocg <- npValidateScalarLogical(compute.ocg, "compute.ocg")
    compute.score <- npValidateScalarLogical(compute.score, "compute.score")
    leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")
    return.kernel.weights <- npValidateScalarLogical(return.kernel.weights, "return.kernel.weights")
    if (!is.numeric(kernel.pow) || length(kernel.pow) != 1L || is.na(kernel.pow) || !is.finite(kernel.pow) || 
        kernel.pow != floor(kernel.pow) || abs(kernel.pow) > .Machine$integer.max) 
        stop("'kernel.pow' must be one finite integer")
    kernel.pow <- as.integer(kernel.pow)
    miss.ty <- missing(tydat)
    miss.ex <- missing(exdat)
    miss.weights <- missing(weights)
    uo.operators <- c("normal", "convolution", "integral")
    if (missing(operator)) 
        operator <- match.arg(operator, choices = names(ALL_OPERATORS))
    else operator <- match.arg(operator, choices = names(ALL_OPERATORS), several.ok = TRUE)
    permutation.operator <- match.arg(permutation.operator, choices = names(PERMUTATION_OPERATORS))
    if (internal.power12.weighted && !internal.power12) 
        stop("invalid use of the internal weighted dual-power kernel-sum route")
    if (internal.bandwidth.divide.weights && (!return.kernel.weights || !bandwidth.divide)) 
        stop("invalid use of the internal divided kernel-weight route")
    invalid.power12.response <- if (internal.power12.weighted) {
        is.null(tydat) || !is.null(weights)
    }
    else {
        !is.null(tydat) || !is.null(weights)
    }
    if (internal.power12 && (invalid.power12.response || !identical(as.double(kernel.pow), 1) || compute.ocg || 
        compute.score || permutation.operator != "none" || return.kernel.weights || return.derivative.kernel.weights || 
        any(operator != "normal"))) 
        stop("invalid use of the internal dual-power kernel-sum route")
    txdat = toFrame(txdat)
    if (!miss.ty && is.vector(tydat)) 
        tydat = as.matrix(tydat)
    if (!isa(bws, "kbandwidth")) {
        if (is.numeric(bws) || is.integer(bws)) {
            tydat.frame <- if (!miss.ty) 
                toFrame(tydat)
            else NULL
            bws = kbandwidth.numeric(bw = as.numeric(bws), nobs = nrow(txdat), xdati = untangle(txdat), 
                ydati = if (!miss.ty) 
                  untangle(tydat.frame)
                else NULL, xnames = names(txdat), ynames = if (!miss.ty) 
                  names(tydat.frame)
                else NULL, ...)
        }
        else {
            bws = kbandwidth(bws, ...)
        }
    }
    bws <- .np_ordered_bandwidth_contract(bws)
    if (internal.power12.weighted && (!identical(bws[["type", exact = TRUE]], "fixed") || !is.matrix(tydat) || 
        ncol(tydat) != 1L || !is.numeric(tydat))) 
        stop("invalid use of the internal weighted dual-power kernel-sum route")
    if (!miss.ex) {
        exdat = toFrame(exdat)
        if (!txdat %~% exdat) 
            stop("'txdat' and 'exdat' are not similar data frames!")
    }
    if (length(bws$bw) != length(txdat)) 
        stop("length of bandwidth vector does not match number of columns of 'txdat'")
    if (length(operator) == 1) 
        operator = rep(operator, length(txdat))
    if (length(operator) != length(txdat)) 
        stop("operator not specified for all variables")
    if (compute.score && compute.ocg) 
        stop("compute.score and compute.ocg are mutually exclusive, and cannot be enabled simultaneously")
    if (compute.score && permutation.operator != "none") 
        stop("compute.score cannot be combined with a permutation operator")
    if (!all(operator[bws$iuno | bws$iord] %in% uo.operators) && !compute.score) 
        stop("unordered and ordered variables may only make use of 'normal', 'convolution' and 'integral' operator types")
    operator.num <- ALL_OPERATORS[operator]
    poperator.num <- PERMUTATION_OPERATORS[permutation.operator]
    beta.kernel <- identical(bws$ckertype, "beta")
    if (beta.kernel) {
        if (!(bws$type %in% c("fixed", "generalized_nn", "adaptive_nn"))) 
            stop("beta kernel sums require a recognized bandwidth mode")
        if (!(as.integer(bws$ckerorder) %in% c(2L, 4L, 6L, 8L))) 
            stop("beta kernel sums require order 2, 4, 6, or 8")
        if (!(bws$ckerbound %in% c("fixed", "range")) || any(!is.finite(bws$ckerlb[bws$icon])) || any(!is.finite(bws$ckerub[bws$icon]))) 
            stop("beta kernel sums require finite fixed or empirical-range bounds")
        if (any(!operator %in% c("normal", "convolution", "derivative", "integral"))) 
            stop("beta kernel sums support operator = \"normal\", \"convolution\", \"derivative\", or \"integral\"")
        if (sum(operator == "derivative") > 1L) 
            stop("beta kernel sums support one direct derivative dimension at a time")
        if (compute.score || compute.ocg || !permutation.operator %in% c("none", "derivative")) 
            stop("beta kernel sums support only derivative permutation operators")
        if (any(operator == "derivative") && permutation.operator == "derivative") 
            stop("direct and permutation beta derivatives cannot be combined")
    }
    if ((any(bws$icon) && !all(vapply(txdat[, bws$icon, drop = FALSE], inherits, logical(1), c("integer", 
        "numeric")))) || (any(bws$iord) && !all(vapply(txdat[, bws$iord, drop = FALSE], inherits, logical(1), 
        "ordered"))) || (any(bws$iuno) && !all(vapply(txdat[, bws$iuno, drop = FALSE], inherits, logical(1), 
        "factor")))) 
        stop("supplied bandwidths do not match 'txdat' in type")
    if (!miss.ty && (nrow(txdat) != nrow(tydat))) 
        stop("number of explanatory data 'txdat' and dependent data 'tydat' do not match")
    if (!miss.ex && leave.one.out) 
        stop("you may not specify 'leave.one.out = TRUE' and provide evaluation data")
    if (!miss.weights && !(is.matrix(weights) && nrow(weights) == nrow(txdat))) 
        stop("improperly specified weight matrix")
    keep.rows <- rep_len(TRUE, nrow(txdat))
    rows.omit <- .np_current_rows_omit(txdat)
    if (!miss.ty) 
        rows.omit <- union(rows.omit, .np_current_rows_omit(tydat))
    if (!miss.weights) 
        rows.omit <- union(rows.omit, .np_current_rows_omit(weights))
    if (length(rows.omit) > 0L) 
        keep.rows[as.integer(rows.omit)] <- FALSE
    if (!any(keep.rows)) 
        stop("Data has no rows without NAs")
    txdat <- txdat[keep.rows, , drop = FALSE]
    if (!miss.ty) 
        tydat <- tydat[keep.rows, , drop = FALSE]
    if (!miss.weights) 
        weights <- weights[keep.rows, , drop = FALSE]
    if (!miss.ex) {
        exdat = na.omit(exdat)
        if (nrow(exdat) == 0) 
            stop("Data has no rows without NAs")
    }
    tnrow = nrow(txdat)
    enrow = (if (miss.ex) 
        tnrow
    else nrow(exdat))
    fold.geometry <- internal.fold.geometry && (leave.one.out || !is.null(internal.fold.train.index)) && 
        bws$type %in% c("generalized_nn", "adaptive_nn") && bws$ncon > 0L
    if (!is.null(internal.fold.train.index) && (!fold.geometry || miss.ex || leave.one.out || length(rows.omit) || 
        length(attr(exdat, "na.action")) || !is.integer(internal.fold.train.index) || length(internal.fold.train.index) != 
        enrow || anyNA(internal.fold.train.index) || any(internal.fold.train.index < 1L | internal.fold.train.index > 
        tnrow))) 
        stop("invalid internal raw delete-one occurrence map")
    if (fold.geometry && (internal.power12 || compute.ocg || compute.score || permutation.operator != 
        "none" || any(operator != "normal") || !kernel.pow %in% c(1, 2))) 
        stop("invalid internal raw delete-one kernel-sum request")
    if (!is.null(internal.eval.train.index)) {
        if (miss.ex || leave.one.out || internal.power12 || bws$type != "generalized_nn" || bws$ncon < 
            1L || length(rows.omit) || length(attr(exdat, "na.action")) || !is.integer(internal.eval.train.index) || 
            length(internal.eval.train.index) != enrow || anyNA(internal.eval.train.index) || any(internal.eval.train.index < 
            1L | internal.eval.train.index > tnrow)) 
            stop("invalid use of the internal mapped NN kernel-sum route")
    }
    twncol = (if (miss.weights) 
        0
    else ncol(weights))
    tyncol = (if (miss.ty) 
        0
    else ncol(tydat))
    dim.in = c(twncol, tyncol, enrow)
    dim.out = c(max(1L, twncol), max(1L, tyncol), enrow)
    length.out = prod(dim.out[which(dim.out > 0)])
    has.permutation <- permutation.operator != "none"
    has.pksum <- has.permutation || compute.score || compute.ocg
    if (has.pksum) {
        npvar <- (if (has.permutation) 
            bws$ncon
        else 0L) + (if (compute.score || compute.ocg) 
            bws$nuno + bws$nord
        else 0L)
        p.length.out <- npvar * length.out
        p.dim.out <- c(dim.out, max(npvar, 0))
    }
    else p.length.out <- 0
    txdat <- adjustLevels(txdat, bws$xdati, allowNewCells = TRUE)
    if (!miss.ex) 
        exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
    if (bws$okertype == "liracine") {
        for (j in which(bws$iord & operator == "integral")) .np_ordered_lr_cumulative_contract(bws$xdati$all.dlev[[j]])
    }
    if (compute.score && bws$okertype %in% c("liracine", "racineliyan")) {
        for (j in which(bws$iord)) {
            if (bws$bw[j] != 0) 
                next
            support <- sort(unique(c(bws$xdati$all.dlev[[j]], dlev(txdat[, j]), if (!miss.ex) dlev(exdat[, 
                j]))))
            gaps <- diff(support)
            if (bws$okertype == "liracine" && operator[j] == "integral") {
                retained <- bws$xdati$all.dlev[[j]]
                offset <- retained - retained[1L]
                lattice <- round(offset)
                if (all(abs(offset - lattice) <= 8 * .Machine$double.eps * pmax(1, abs(offset))) && tail(lattice, 
                  1L) < .Machine$integer.max) {
                  donor <- dlev(txdat[, j])
                  nearest <- pmin(tail(retained, 1L), pmax(retained[1L], retained[1L] + round(donor - 
                    retained[1L])))
                  gaps <- c(gaps, abs(donor - nearest))
                }
            }
            if (any(gaps > 0 & gaps < 1 - 8 * .Machine$double.eps)) 
                stop("ordered bandwidth score at lambda = 0 is not finite for distances below 1; use an interior bandwidth for scores", 
                  call. = FALSE)
        }
    }
    if (!miss.ex) 
        npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")
    if (miss.ex) 
        teval <- txdat
    else teval <- exdat
    txdat = toMatrix(txdat)
    tuno = txdat[, bws$iuno, drop = FALSE]
    tcon = txdat[, bws$icon, drop = FALSE]
    tord = txdat[, bws$iord, drop = FALSE]
    if (!miss.ex) {
        exdat = toMatrix(exdat)
        euno = exdat[, bws$iuno, drop = FALSE]
        econ = exdat[, bws$icon, drop = FALSE]
        eord = exdat[, bws$iord, drop = FALSE]
    }
    else {
        euno = data.frame()
        eord = data.frame()
        econ = data.frame()
    }
    nkw <- (if (return.kernel.weights) 
        tnrow * enrow
    else 0)
    need.pkw <- isTRUE(return.derivative.kernel.weights) && return.kernel.weights && has.pksum && (p.length.out > 
        0L)
    if (internal.power12) {
        return.names <- c("ksum", "ksum.power2")
    }
    else {
        return.names <- c("ksum", "kernel.weights", "p.ksum")
        if (need.pkw) 
            return.names <- c(return.names, "p.kernel.weights")
    }
    myopti = list(num_obs_train = tnrow, num_obs_eval = enrow, num_uno = bws$nuno, num_ord = bws$nord, 
        num_con = bws$ncon, int_LARGE_SF = SF_ARB, BANDWIDTH_reg_extern = switch(bws$type, fixed = BW_FIXED, 
            generalized_nn = BW_GEN_NN, adaptive_nn = BW_ADAP_NN), int_MINIMIZE_IO = if (isTRUE(getOption("np.messages"))) IO_MIN_FALSE else IO_MIN_TRUE, 
        kerneval = switch(bws$ckertype, gaussian = CKER_GAUSS + bws$ckerorder/2 - 1, epanechnikov = CKER_EPAN + 
            bws$ckerorder/2 - 1, uniform = CKER_UNI, beta = CKER_COORDINATE), ukerneval = switch(bws$ukertype, 
            aitchisonaitken = UKER_AIT, liracine = UKER_LR), okerneval = switch(bws$okertype, wangvanryzin = OKER_WANG, 
            liracine = OKER_LR, nliracine = OKER_NLR, racineliyan = OKER_RLY), miss.ex = miss.ex, leave.one.out = leave.one.out, 
        bandwidth.divide = bandwidth.divide, mcv.numRow = attr(bws$xmcv, "num.row"), wncol = dim.in[1], 
        yncol = dim.in[2], int_do_tree = npDoTreeOrCategoricalCompress(ncon = bws$ncon, ncat = bws$nuno + 
            bws$nord, bws = bws), return.kernel.weights = return.kernel.weights, permutation.operator = poperator.num, 
        compute.score = compute.score, compute.ocg = compute.ocg)
    myopti <- c(myopti, npContinuousKernelDescriptorOptions(bws))
    myopti <- c(myopti, list(divide.returned.kernel.weights = internal.bandwidth.divide.weights))
    myopti <- c(myopti, list(categorical.compress = beta.kernel && bws[["nuno", exact = TRUE]] + bws[["nord", 
        exact = TRUE]] > 0L && npStrictLogicalOption("np.categorical.compress", TRUE), tree.outer.blas = internal.tree.outer.blas))
    cker.bounds.c <- npKernelBoundsMarshal(bws$ckerlb[bws$icon], bws$ckerub[bws$icon])
    if (fold.geometry) 
        myopti$leave.one.out <- FALSE
    myopti <- as.integer(myopti)
    if (fold.geometry) {
        attr(myopti, "np.fold.train.index") <- (if (is.null(internal.fold.train.index)) 
            seq_len(tnrow)
        else internal.fold.train.index) - 1L
    }
    if (!is.null(internal.eval.train.index)) 
        attr(myopti, "np.eval.train.index") <- internal.eval.train.index - 1L
    asDouble <- function(data) {
        if (is.null(data)) {
            result <- as.double(0)
        }
        else {
            result <- as.double(data)
        }
        return(result)
    }
    if (internal.power12) {
        myout <- .np_with_nn_radius_context(.Call("C_np_kernelsum_power12", asDouble(tuno), asDouble(tord), 
            asDouble(tcon), asDouble(tydat), asDouble(weights), asDouble(euno), asDouble(eord), asDouble(econ), 
            as.double(c(bws$bw[bws$icon], bws$bw[bws$iuno], bws$bw[bws$iord])), as.double(bws$xmcv), 
            as.double(attr(bws$xmcv, "pad.num")), as.integer(c(operator.num[bws$icon], operator.num[bws$iuno], 
                operator.num[bws$iord])), myopti, as.double(kernel.pow), as.integer(length.out), as.integer(p.length.out), 
            as.integer(nkw), as.double(cker.bounds.c$lb), as.double(cker.bounds.c$ub), PACKAGE = "np"), 
            continuous.names = bws[["xnames", exact = TRUE]][bws[["icon", exact = TRUE]]])[return.names]
    }
    else {
        myout <- .np_with_nn_radius_context(.Call("C_np_kernelsum", asDouble(tuno), asDouble(tord), asDouble(tcon), 
            asDouble(tydat), asDouble(weights), asDouble(euno), asDouble(eord), asDouble(econ), as.double(c(bws$bw[bws$icon], 
                bws$bw[bws$iuno], bws$bw[bws$iord])), as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")), 
            as.integer(c(operator.num[bws$icon], operator.num[bws$iuno], operator.num[bws$iord])), myopti, 
            as.double(kernel.pow), as.integer(length.out), as.integer(p.length.out), as.integer(nkw), 
            as.double(cker.bounds.c$lb), as.double(cker.bounds.c$ub), PACKAGE = "np"), continuous.names = bws[["xnames", 
            exact = TRUE]][bws[["icon", exact = TRUE]]])[return.names]
    }
    if (!beta.kernel && twncol > 1L && tyncol > 1L) {
        decode.roles <- function(value, blocks = 1L) {
            dim(value) <- c(tyncol, twncol, enrow, blocks)
            as.vector(aperm(value, c(2L, 1L, 3L, 4L)))
        }
        myout[["ksum"]] <- decode.roles(myout[["ksum"]])
        if (has.pksum && p.length.out > 0L) 
            myout[["p.ksum"]] <- decode.roles(myout[["p.ksum"]], npvar)
    }
    if (dim.out[1] > 1) {
        dim(myout[["ksum"]]) <- dim.out
        if (dim.out[2] < 2) 
            dim(myout[["ksum"]]) <- dim(myout[["ksum"]])[-2]
    }
    else if (max(dim.out) > 1) {
        dim(myout[["ksum"]]) <- dim.out[dim.out > 1]
        if (miss.weights) 
            myout[["ksum"]] <- aperm(myout[["ksum"]])
    }
    if (internal.power12) {
        if (dim.out[1] > 1) {
            dim(myout[["ksum.power2"]]) <- dim.out
            if (dim.out[2] < 2) 
                dim(myout[["ksum.power2"]]) <- dim(myout[["ksum.power2"]])[-2]
        }
        else if (max(dim.out) > 1) {
            dim(myout[["ksum.power2"]]) <- dim.out[dim.out > 1]
            if (miss.weights) 
                myout[["ksum.power2"]] <- aperm(myout[["ksum.power2"]])
        }
    }
    if (return.kernel.weights) {
        kw <- matrix(data = myout[["kernel.weights"]], nrow = tnrow, ncol = enrow)
    }
    else {
        kw <- NULL
    }
    if (need.pkw) {
        raw.pkw <- myout[["p.kernel.weights"]]
        if (length(raw.pkw) > 0L) {
            if (npvar == 1L) {
                p.kw <- matrix(data = raw.pkw, nrow = tnrow, ncol = enrow)
            }
            else {
                p.kw <- array(data = raw.pkw, dim = c(tnrow, enrow, npvar))
            }
        }
        else {
            p.kw <- NULL
        }
    }
    else {
        p.kw <- NULL
    }
    if (has.pksum && (p.length.out > 0)) {
        dim.p <- p.dim.out[which(p.dim.out > 1)]
        if (length(dim.p) == 0) 
            dim.p <- 1
        p.myout <- matrix(data = myout[["p.ksum"]], ncol = npvar)
        ip <- integer(0)
        if (has.permutation && (bws$ncon > 0)) 
            ip <- which(bws$icon)
        if (compute.ocg || compute.score) {
            if (bws$nuno > 0) 
                ip <- c(ip, which(bws$iuno))
            if (bws$nord > 0) 
                ip <- c(ip, which(bws$iord))
        }
        if (length(ip) != npvar) 
            stop("internal kernel-sum permutation dimension mismatch")
        block.order <- order(ip)
        p.myout <- p.myout[, block.order, drop = FALSE]
        if (!is.null(p.kw) && npvar > 1L) 
            p.kw <- p.kw[, , block.order, drop = FALSE]
        p.myout <- array(data = as.vector(p.myout), dim = dim.p)
    }
    else {
        p.myout <- NULL
    }
    result <- npkernelsum(bws = bws, eval = teval, ksum = myout[["ksum"]], kw = kw, p.ksum = p.myout, 
        p.kw = p.kw, ntrain = tnrow, trainiseval = miss.ex)
    if (internal.power12) 
        result$ksum.power2 <- myout[["ksum.power2"]]
    result
}
