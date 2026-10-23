
##' @title {Densité attendue}
##' @description Estime la densité attendue et son intervalle de
##'     confiance à l'aide d'un modèle auto-régressif à retards
##'     échelonnés.
##' @param clean de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param startr date de début des lâchers de mâles stériles, sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @param ... Arguments supplémentaires passés aux fonctions en aval.
##' @return Un objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 5 colonnes
##'     * `period` vecteur de dates de début de période sous la
##'        forme d'un facteur au format "yyyy-mm-dd".
##'     * `m` vecteur numérique de densités apparentes.
##'     * `E` vecteur numérique de densités attendues.
##'     * `n` vecteur numérique du nombre de sessions de capture.
##'     * `itime` vecteur numérique d'indicateurs temporels.
##' @details La densité attendue est estimée par la fonction
##'     `ARDL::ardl'. Un décalage d'ordre 1 est estimé pour la variable
##'     dépendante et pour les deux densités apparentes de `control1` et
##'     `control2`. Un test aux bornes est effectué pour évaluer
##'     l'existence de processus auto-régressifs à court et moyen termes.
##' @keywords exposition
##' @importFrom dplyr filter select mutate left_join join_by
##' @importFrom stats aggregate predict ts window
##' @importFrom ARDL ardl bounds_f_test
##' @export
expected <- function(clean, startr, ...){
    library(AICcmodavg)
    library(ARDL)
    ttt <- levels(factor(as.character(clean$treatment)))
    treated <- ttt[1]
    lev <- levels(clean$period)
    stepd <- as.numeric(as.Date(lev[2]) - as.Date(lev[1]))
    stdate <- if(treated == 'bsit1') as.Date(startr) + stepd else as.Date(startr)
    ## position de la fin des données d'apprentissage du futur modèle
    w <- which.min(as.Date(lev) <= stdate)

    ## Agrégation et préparation du data.frame de base
    myd <- data.frame(
        y  = tapply(clean$m[clean$treatment == treated],
                    clean$period[clean$treatment == treated],
                    sum),
        y1 = tapply(clean$m[clean$treatment == "control1"],
                    clean$period[clean$treatment == "control1"],
                    sum),
        y2 = tapply(clean$m[clean$treatment == "control2"],
                    clean$period[clean$treatment == "control2"],
                    sum)) %>%
        mutate(
            y1_lag1 = c(NA, y1[-length(y1)]),
            y2_lag1 = c(NA, y2[-length(y2)]))

    ## Installation et chargement du package
    ## install.packages("tscount")
    library(tscount)

    X1 <- switch(
    treated,
    "bsit2" = na.omit(
        as.matrix(
            base::subset(
                      myd,
                      subset =  apply(myd, 1, function(x) !any(is.na(x))) &
                          row(myd) <= w,
                      select = -1)
        )
    ),
    "bsit1" = na.omit(
        as.matrix(
            base::subset(
                      myd,
                      subset =  apply(myd, 1, function(x) !any(is.na(x))) &
                          row(myd) <= w,
                      select = -c(1, 4, 5))
        )

    )
    )
    X2 <- switch(
        treated,
        "bsit2" = na.omit(
            as.matrix(
                base::subset(
                          myd,
                          subset = apply(myd, 1, function(x) !any(is.na(x))) &
                              row(myd) > w,
                          select = -1)
                )
        ),
        "bsit1" = na.omit(
            as.matrix(
                base::subset(
                          myd,
                          subset = apply(myd, 1, function(x) !any(is.na(x))) &
                              row(myd) > w,
                          select = -c(1, 4, 5))
                )
        )
        )

    ## 2. Ajustement du modèle tsglm
    ## model = list(past_obs = 1) spécifie un terme autorégressif d'ordre 1 : AR(1)
    ar1 <- tsglm(
        myd$y[2:w],
        model = list(past_obs = 1),
        xreg = X1,
        distr = "nbinom",
        link = "log")

    print(summary(ar1))

    ## --
    pred <- predict(
        ar1,
        n.ahead = nrow(X2),          # Nombre de pas en avant
        newobs = X2,    # Nouvelles valeurs des covariables
        level = 0.95,         # Niveau de l'intervalle de confiance (95%)
        method = "conddistr") # Méthode analytique (r

    myd$E <- c(NA, fitted(ar1), pred$pred)
    ## 5. Jointure et finalisation
    mydf <- dplyr::left_join(
                       dplyr::filter(clean,
                                     treatment == treated),
                       na.omit(myd) %>%
                       dplyr::mutate(
                                  period = factor(lev[-1])) %>%
                       dplyr::select(period, E),
                       by = dplyr::join_by("period")) %>%
        dplyr::mutate(itime = as.numeric(as.Date(period) - as.Date(lev[1])) / stepd)
    class(mydf) <- c("expected", class(mydf))
    return(mydf)
    }

##' @title Méthode `plot` pour les objets de classe `expected`
##' @description Produit deux graphiques: (a) quantiles-quantiles de la
##' densité apparente vs densité attendue; (b) graphes superposés de la
##' densité apparente et de la densité attendue en fonction du temps.
##' @param x objet de classe `expected`-
##' @param startr chaîne de caractères représentant la date de début
##' des lâchers de mâles stériles auj format yyyy-mm-dd
##' @param ... arguments supplémentaires
##' @return Un objet graphique de classe `grObj`
##' @keywords graphics
##' @importFrom reshape2 melt
##' @importFrom dplyr select
##' @importFrom lattice xyplot
##' @importFrom lattice qq
##' @importFrom lattice panel.abline
##' @importFrom latticeExtra layer
##' @importFrom cowplot plot_grid
##' @export
plot.expected <- function(x, startr, ...){
    myx <- base::subset(x,
                        as.Date(period) <= as.Date(startr)) %>%
        stats::aggregate(
                   m ~ period + itime + E,
                   FUN = sum)

    myex <- reshape2::melt(
                          base::subset(myx,
                                       as.Date(period) <= as.Date(startr)) |>
                          dplyr::select(period, E, m),
                          id.vars = "period",
                          measure.vars = c("m", "E")
                           )
    g1 <- lattice::xyplot(E + m ~ as.Date(period),
                          type = 'l',
                          data = myx,
                          subscripts =T,
                          grid = T,
                          xlab = "",
                          ylab = "densités",
                          auto.key = list(space = "top"),
                          panel = panel.superpose,
                          panel.groups = panel.average,
                          horizontal = F) +
        latticeExtra::layer(
                          lattice::panel.abline(
                                       v = as.Date(startr),
                                       lty = 4, col = 2),
                          data = list(startr = startr))
    g2 <- qq(variable ~ value,
             data = myex,
             xlab = "quantiles de densité apparente",
             ylab = "quantiles de densité attendue",
             pch = 19) +
        latticeExtra::layer(panel.abline(c(0,1)))
    cowplot::plot_grid(g1, g2, ncol = 2,
                       labels = c("(a)", "(b)"))
}

