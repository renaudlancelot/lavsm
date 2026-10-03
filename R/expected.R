##' @title {Densité attendue}
##' @description Estime la densité attendue.
##' @param clean objet de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param start date de début des lâchers de mâles stériles sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @param type méthode d'estimation
##' * `s`: appelle la fonction `lavsm::expected_simple`,
##' * 'f': appelle la fonction `lavsm::expected_rf.
##' Voir les pages d'aide de ces fonctions pour les détails.
##' @return objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 2 colonnes:
##' * `period`: vecteur de dates de début de période sous la
##'   forme d'un facteur "yyyy-mm-dd".
##' * `E`: vecteur numérique de densités attendues
##' @export
expected <- function(clean, start, type = c('s', 'f')){
    switch(
        type,
        's' = expected_simple(clean, start),
        'f' = expected_rf(clean, start)
        )
}


##' @title {Densité attendue moyenne pondérée par site de pièges témoins}
##' @description Estime, à l'aide d'un programme d'optimisation
##'     quadratique, les coefficients de la combinaison linéaire des
##'     moyennes des sites de pièges témoins.
##' @param clean objet de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param start date de début des lâchers de mâles stériles sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @return objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 2 colonnes:
##' * `period`: vecteur de dates de début de période sous la
##'   forme d'un facteur au format "yyyy-mm-dd".
##' * `E`: vecteur numérique de densités attendues
##' @keywords exposition
##' @importFrom dplyr filter
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom pracma lsqlincon
##' @export
expected_simple <- function(clean, start){
    lev <- levels(clean$period)
    ttt <- levels(clean$treatment)
    treated <- ttt[1]
    X <- clean %>%
        dplyr::filter(
                   as.Date(period) <= as.Date(start) &
                   grepl("control", treatment)) %>%
        dplyr::select(
                   treatment, piege_id, period, m) %>%
        dplyr::mutate(
                   treatment = factor(as.character(treatment)),
                   period = as.character(period)) %>%
        base::by(.,
                 list(treatment = .$treatment),
                 function(x){
                     data.frame(
                         treatment = unique(x$treatment),
                         period = unique(x$period),
                         E = tapply(x$m, x$period, mean)
                     )}) %>%
        do.call(rbind, .)

    ## prepare for optimisation with pracma::lsqlincon
    lev <- levels(X$treatment)
    A <- tapply(X$E,
                list(X$period,
                     X$treatment),
                mean)

    d <- dplyr::filter(clean,
                       treatment == treated,
                       as.Date(period) <= as.Date(start)) %>%
        dplyr::mutate(
                   period = factor(as.character(period))) %>%
        aggregate(m ~ period,
                  FUN = mean) %>%
        dplyr::mutate(y = m,
                      period = NULL,
                      m = NULL) %>%
        unlist()

    Cx <- A
    ## Optimisation Equality constraints
    Aeq <- matrix(rep(0, ncol(Cx)),
                  ncol = ncol(Cx))
    beq <- 0
    lb <- rep(0, ncol(Cx))
    ub <- rep(1, ncol(Cx))
    ## And solve:
    b <- pracma::lsqlincon(
                     C = Cx,
                     d = d,
                     Aeq = Aeq,
                     beq = beq,
                     lb = lb,
                     ub = ub)

    ## Densite attendue
    res <- data.frame(
        period = levels(clean$period),
        y1 = with(subset(clean, treatment == lev[1]),
                            tapply(m, period, mean)),
        y2 = with(subset(clean, treatment == lev[2]),
                  tapply(m, period, mean)),
        y = with(subset(clean, treatment == treated),
                 tapply(m, period, mean))) %>%
        mutate(E = b[1] * y1 + b[2] * y2,
               y1 = NULL,
               y2 = NULL)
    class(res) <- c("expected", class(res))
    return(res)
}

##' @title {Densité attendue moyenne estiméee par une Forêt Aléatoire}
##' @description Estime la densité attendue à l'aide d'un modèle
##' RandomForest.
##' @param clean de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param start date de début des lâchers de mâles stériles, sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @return objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 2 colonnes:
##' * `period`: vecteur de dates de début de période sous la
##'   forme d'un facteur "yyyy-mm-dd".
##' * E: vecteur numérique de densités attendue
##' @details La densité attendue est estimée par la fonction
##' `randomForest::randomForest'.
##' @keywords exposition
##' @importFrom dplyr filter
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom stats aggregate
##' @importFrom randomForest randomForest
##' @export
expected_rf <- function(clean, start){
    lev <- levels(clean$period)
    ttt <- levels(clean$treatment)
    treated <- ttt[1]
    ## Densite attendue
    X <- with(
        subset(
            clean,
            piege_id %in% unique(
                              clean$piege_id[clean$treatment != treated])) %>%
        mutate(
            piege_id = factor(as.character(piege_id))),
        tapply(m,
               list(period, piege_id),
               mean)) |>
        as.data.frame()

    y <- with(
        subset(
            clean,
            piege_id %in% unique(
                              clean$piege_id[clean$treatment == treated])
        ) %>%
        mutate(
            period = factor(as.character(period))
        ),
        tapply(m, period, mean)) %>%
        unlist() %>%
        matrix(ncol = 1)

    yX <- cbind(y, X)
    cond <- as.Date(lev) <= as.Date(start)
    set.seed(111)
    X.rf <- randomForest::randomForest(
                              y ~ .,
                              data = base::subset(yX, cond)
                             )
    y.pred <- predict(X.rf, X)
    res <- data.frame(
        period = lev,
        E  = y.pred
    )

    class(res) <- c("expected", class(res))
    return(res)
}


##' @title {Comparaison de deux méthodes d'estimation de la densité
##'     attendue}
##' @description Les deux méthodes de construction d'un témoin
##'     synthétique sont comparées avec deux périodes d'observation
##'     différentes, à l'aide de deux graphiques: (1) graphique
##'     quantiles - quantiles et (2) distribution en fonction du
##'     temps. Dans chaque cas, l'élément de comparaison est la
##'     densité apparente dans le site traité avant le début de la
##'     lutte.
##' @param x objet de classe `expected', héritant de la classe
##'     `data.frame`, avec 3 colonnes: (i) période, (ii) densité
##'     apparente et (iii) densité attendue dans le site 1.
##' @param y1 objet de classe `expected', héritant de la classe
##'     `data.frame`, avec 2 colonnes: (i) période, (ii) densité
##'     attendue dans le site 1.
##' @param x2 objet de classe `expected', héritant de la classe
##'     `data.frame`, avec 3 colonnes: (i) période, (ii) densité
##'     apparente et (iii) densité attendue dans le site 2.
##' @param y2 objet de classe `expected', héritant de la classe
##'     `data.frame`, avec 2 colonnes: (i) période, (ii) densité
##'     attendue dans le site 2.
##' @param start1 date de début des lâchers de mâles stériles dans le
##'     site 1, sous la forme d'une chaîne de caractères au format
##'     "yyyy-mm-dd".
##' @param start2 date de début des lâchers de mâles stériles dans le
##'     site 1, sous la forme d'une chaîne de caractères au format
##'     "yyyy-mm-dd".
##' @param ...
#'  @return objet graphique (grille de grOb's).
##' @keywords plot
##' @importFrom dplyr filter
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom grDevices grey
##' @importFrom grDevices extendrange
##' @importFrom stats predict
##' @importFrom lattice qq
##' @importFrom lattice xyplot
##' @importFrom lattice panel.grid
##' @importFrom lattice panel.abline
##' @importFrom latticeExtra useOuterStrips
##' @importFrom cowplot plot_grid
##' @export
plot.expected <- function(x, y1, x2, y2,
                          start1 = "2025-08-26",
                          start2 = "2026-03-05",
                          ...){

    L <- list(x1 = x, y1, x2, y2)

    rls1 <- as.Date(rep(c(start1, start2), each = 2))

    X <- lapply(seq_along(L),
                function(z){
                    Y <- if(z %in% c(1, 3))
                             dplyr::select(L[[z]], y, period, E) %>%
                                 dplyr::filter(as.Date(period) <= rls1[z])
                         else
                             dplyr::select(L[[z]], period, E) %>%
                                 dplyr::filter(as.Date(period) <= rls1[z])
                    Y$treatment <- if(z %in% 1:2) "bsit1" else "bsit2"
                    Y$optm <- if(z %in% c(1, 3)) "simple" else "randomForest"
                    return(Y)
                })

    Es  <- rbind(
        rbind(
            ## bsit1, optm simple
            rbind(
                cbind(y = X[[1]]$y,
                      type = "apparente",
                      X[[1]][ , -c(1, 3)]
                      ),
                cbind(y = X[[1]]$E,
                      type = "attendue",
                      X[[1]][ , -c(1, 3)]))),
        ## bsit2, optm simple
        rbind(
            cbind(y = X[[3]]$y,
                  type = "apparente",
                  X[[3]][ , -c(1, 3)]),
            cbind(y = X[[3]]$E,
                  type = "attendue",
                  X[[3]][ , -c(1, 3)]
                  )),
        rbind(
            ## bsit1, optm randomForest
            rbind(
                cbind(y = X[[1]]$y,
                      type = "apparente",
                      X[[2]][ , -2]
                      ),
                cbind(y = X[[2]]$E,
                      type = "attendue",
                      X[[2]][ , -2]
                      )
            ),
            ## bsit2, optm randomForest
            rbind(
                cbind(y = X[[3]]$y,
                      type = 'apparente',
                      X[[4]][ , -2]),
                cbind(y = X[[4]]$E,
                      type = "attendue",
                      X[[4]][ , -2]))
        )) %>%
        mutate(
            treatment = factor(treatment),
            type = factor(type),
            optm = factor(optm))

    mycols <-  c("orange3", "darkblue")

    g1 <- lattice::qq(type ~ y | treatment * optm,
             data = Es,
             panel = function(x, y){
                 lattice::panel.grid()
                 lattice::panel.abline(c(0, 1),
                              col = 1, lwd = 2, lty = 2)
                 lattice::panel.qq(x, y)
             }) %>%
        latticeExtra::useOuterStrips()

    g2 <- lattice::xyplot(
        y ~ as.Date(period) | treatment * optm,
        subscripts = T,
        data = Es,
        xlab = "Date d'obervation",
        ylab = "",
        ylim = extendrange(Es$y, f = c(0, .15)),
        type = 'l',
        key = list(
            corner = c(0, 1),
            x = .06, y = .93,
            background = grey(.95),
            text = list(c("Densité apparente",
                          "Densité attendue"), cex = .8),
            lines = list(col = mycols)),
        panel = function(x, y, subscripts){
            lattice::panel.grid()
            d <- levels(Es$type)
            for(i in 1:2){
                k <- mycols[i]
                X <- x[Es$type[subscripts] == d[i]]
                Y <- y[Es$type[subscripts] == d[i]]
                lattice::llines(X, Y, col = k)
                }
        }) %>%
        latticeExtra::useOuterStrips()

    cowplot::plot_grid(
                 g1, g2,
                 ncol = 2,
                 labels = c('(a)', '(b)')
             )
}
