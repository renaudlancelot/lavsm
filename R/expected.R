##' @title {Densité attendue}
##' @description Estime la densité attendue.
##' @param clean objet de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param start date de début des lâchers de mâles stériles sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @param type méthode d'estimation
##' * `s`: appelle la fonction `lavsm::expected_simple`,
##' * `r`: appelle la fonction `lavsm::expected_reclass`,
##' * 'f': appelle la fonction `lavsm::expected_rf.
##' Voir les pages d'aide de ces fonctions pour les détails.
##' @return objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 2 colonnes:
##' * `period`: vecteur de dates de début de période sous la
##'   forme d'un facteur "yyyy-mm-dd".
##' * `E`: vecteur numérique de densités attendues
##' @export
expected <- function(clean, start, type = c('s', 'r', 'f')){
    switch(
        type,
        's' = expected_simple(clean, start),
        'r' = expected_reclass(clean, start),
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

##' @title {Densité attendue moyenne pondérée par classe de pièges}
##' @description Estime, à l'aide d'un programme d'optimisation
##'     quadratique, les coefficients de la combinaison linéaire des
##'     données des pièges reclassés en deux catégories minimisant la variance
##'     intra-classe et maximisant la variance inter-classe.
##' @param clean objet de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param start date de début des lâchers de mâles stériles sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @return objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 2 colonnes:
##' * `period`: vecteur de dates de début de période sous la
##'   forme d'un facteur "YYYY-mm-dd".
##' * E: vecteur numérique de densités attendues par période.
##' @details Une typologie des pièges de la zone traitée est effectuée
##'     sur le tableau croisant les périodes (en lignes) et les piàges
##'     (en colonnes), à l'aide d'une analyse en composantes
##'     principales (ACP). Les profils par période des pièges des
##'     zones témoins sont projetés dans le repère orthonormé de cette ACP. Deux
##'     classes de pièges sont définies en faisant une classification
##'     ascendante hiérarchique sur les coordonnéees de l'ensemble des
##'     pièges (traités et témoins).
##' @keywords exposition
##' @importFrom dplyr filter
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom ade4 dudi.pca
##' @importFrom ade4 suprow
##' @importFrom stats dist
##' @importFrom stats hclust
##' @importFrom stats cutree
##' @importFrom pracma lsqlincon
##' @export
expected_reclass <- function(clean, start){
    lev <- levels(clean$period)
    ttt <- levels(clean$treatment)
    treated <- ttt[1]
    X <- clean |>
        dplyr::filter(
                   as.Date(period) <= as.Date(start) &
                   grepl("control", treatment)) |>
        dplyr::select(
                   treatment, piege_id, period, m) |>
        dplyr::mutate(.,
                      piege_id <- factor(as.character(piege_id)),
                      treatment = factor(as.character(.$treatment)),
                      period = factor(as.character(.$period)))

    sup <- tapply(X$m,
                  list(X$period,
                       X$piege_id
                       ),
                  mean) |>
        as.matrix() |>
        base::subset(
                  select = apply(
                      .,
                      2,
                      function(x)
                          !any(is.na(x)))) |>
        t()


    d <- dplyr::filter(
                    clean,
                    treatment == treated,
                    as.Date(period) <= as.Date(start))

    Y <- tapply(
        d$m,
        list(
            piege_id = factor(as.character(d$piege_id)),
            period = factor(as.character(d$period))),
        mean) |>
        as.matrix()

    Ysup <- rbind(Y, sup) |>
        scale()

    acp <- ade4::dudi.pca(
                     Ysup[1:nrow(Y), ],
                     center = F,
                     scale = F,
                     scannf = F,
                     nf = ncol(Y))
    oli <- acp$li
    sli <- ade4::suprow(acp, Ysup[-(1:nrow(Y)), ])$lisup
    li <- rbind(oli, sli)
    d <- dist(li)
    h <- hclust(d, method = 'ward.D2')
    k2 <- cutree(h, k = 2)
    L <- list()
    L$x1 <- dplyr::filter(
                       clean,
                       grepl("control", treatment) &
                       piege_id %in% rownames(li[k2 == 1, ])
                   ) |>
        dplyr::select(piege_id) %>%
        unlist() %>%
        as.character() %>%
        unique()

    L$x2 <- dplyr::filter(clean,
                          grepl("control", treatment) &
                          piege_id %in% rownames(li[k2 == 2, ])
                          )  |>
        dplyr::select(piege_id) %>%
        unlist() %>%
        as.character() %>%
        unique()

    A <- cbind(
        y1 = with(
            base::subset(
                      clean,
                      piege_id %in% L$x1 &
                      as.Date(period) <= as.Date(start)) |>
            dplyr::mutate(
                       period = factor(as.character(period))),
            tapply(m, period, mean)
        ),
        y2 = with(
            base::subset(
                      clean,
                      piege_id %in% L$x2 &
                      as.Date(period) <= as.Date(start)) |>
            dplyr::mutate(
                       period = factor(as.character(period))),
            tapply(m, period, mean)
        )
    )


    d <- dplyr::filter(clean,
                       treatment == treated,
                       as.Date(period) <= as.Date(start)) |>
        dplyr::mutate(
                   period = factor(as.character(period))) |>
        stats::aggregate(m ~ period,
                  FUN = mean) |>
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
        y1 = with(subset(clean, piege_id %in% L$x1),
                  tapply(m, period, mean)),
        y2 = with(subset(clean, piege_id %in% L$x2),
                  tapply(m, period, mean))) |>
        dplyr::mutate(
                   E = b[1] * y1 + b[2] * y2,
                   y1 = NULL,
                   y2 = NULL
               )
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
##' `missForest::missForest'.
##' @keywords exposition
##' @importFrom dplyr filter
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom stats aggregate
##' @importFrom missForest missForest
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
                              clean$piege_id[clean$treatment != treated])),
        tapply(m,
               list(piege_id, period),
               mean)) |>
        as.matrix()

    y <- with(
        subset(clean,
               piege_id %in% unique(clean$piege_id[clean$treatment == treated])),
        tapply(m, period, mean))

    y <- ifelse(
        as.Date(lev) >= as.Date(start),
        NA, y)

    yX <- cbind(y = y,
                X) |>
        missForest::missForest()

    res <- data.frame(
        period = levels(clean$period),
        E = yX$ximp$y
    )
    class(res) <- c("expected", class(res))
    return(res)
}


