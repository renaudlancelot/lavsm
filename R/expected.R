c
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
##' @importFrom stats aggregate predict fitted
##' @importFrom tscount tsglm
##' @export
expected <- function(clean, startr, ...){
    ttt <- levels(factor(as.character(clean$treatment)))
    treated <- ttt[1]
    lev <- levels(clean$period)
    N <- length(lev)
    stepd <- as.numeric(as.Date(lev[2]) - as.Date(lev[1]))
    stdate <- if(treated == 'bsit1') as.Date(startr) + stepd else as.Date(startr)
    ## position de la fin des données d'apprentissage du futur modèle
    w <- which.min(as.Date(lev) <= stdate)
    ## Agrégation et préparation du data.frame de base
    myoffset <- with(
        base::subset(clean,
                     subset = treatment == treated),
        tapply(m, period, length)
        )

    myd <- data.frame(
        y  = tapply(clean$m[clean$treatment == treated],
                    clean$period[clean$treatment == treated],
                    sum),
        y1 = tapply(clean$m[grepl("control1", clean$treatment)],
                    clean$period[grepl("control1", clean$treatment)],
                    mean),
        y2 = tapply(clean$m[clean$treatment == "control2"],
                    clean$period[clean$treatment == "control2"],
                    mean)
    ) %>%
        dplyr::mutate(
                   y1Lag = lag(y1),
                   y2Lag = lag(y2)
                   )

    myd1 <- subset(
        myd,
        dplyr::between(row(myd), 2, w)
        ) %>%
        na.omit()

    off <- myoffset[2:w]

    myd1 <- myd1 %>%
        mutate(
            off = off, .before = 0
        )

    off2 <- myoffset [(w+1):N]
    myd2 <- base::subset(
                      myd,
                      dplyr::between(row(myd), w+1, N)) %>%
        mutate(y = NULL,
               off = off2, .before = 0
               ) %>%
        na.omit()

    m1 <- aods3::aodml(
                     y ~ log(y1) + log(y2) + log(y1Lag) + offset(log(off)),
                     data = myd1,
                     link = "log",
                     family = "nb"
                 )

    print(summary(m1))

    pred <- predict(
        m1, newdata = myd2, type = "response")


    myd <- data.frame(
        E = c(
            fitted(m1) / myd1$off,
            pred / myd2$off),
        period = factor(lev[-1])
    )

    ## 5. Jointure et finalisation
    mydf <- dplyr::left_join(
                       base::subset(clean,
                                    treatment == treated),
                       myd,
                       by = dplyr::join_by("period")) %>%
        dplyr::mutate(itime = as.numeric(as.Date(period) - as.Date(lev[1])) / stepd)
    class(mydf) <- c("expected", class(mydf))
    return(mydf)
    }

##' @title {Auto-témoin}
##' @description Cette fonction estime la densité attendue par la
##'     densité apparente moyenne par période du site étudié.
##' @param clean de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param focus site étudié.
##' @param ... Arguments supplémentaires passés aux fonctions en aval.
##' @return Un objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 5 colonnes * `period` vecteur de dates de
##'     début de période sous la forme d'un facteur au format
##'     "yyyy-mm-dd".  * `m` vecteur numérique de densités apparentes.
##'     * `E` vecteur numérique de densités attendues.  * `n` vecteur
##'     numérique du nombre de sessions de capture.  * `itime` vecteur
##'     numérique d'indicateurs temporels.
##' @keywords exposition
##' @importFrom dplyr filter select mutate left_join join_by
##' @importFrom stats aggregate
##' @export
autocontrol <- function(clean, focus, ...){
    lev <- levels(clean$period)
    stepd <- as.numeric(as.Date(lev[2]) - as.Date(lev[1]))

    ## Agrégation et préparation du data.frame de base
    auto <- dplyr::left_join(
                       ## données élémentaires du site focus
                       base::subset(
                                 clean,
                                 treatment == focus),
                       ## moyennes par périude des do=nnées du site
                       ## focusq
                       stats::aggregate(
                                  cbind(E = m) ~ period + treatment,
                                  data = base::subset(
                                                   clean,
                                                   treatment == focus),
                                  FUN = mean),
                       by = dplyr::join_by(
                                       treatment,
                                       period)) %>%
        dplyr::select(
                   treatment, period, piege_id, m, E) %>%
        dplyr::mutate(
                   itime = as.numeric(
                       as.Date(period) - as.Date(lev[1])) / stepd)
    class(auto) <- c("expected", class(auto))
    return(auto)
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
    library(lattice)
    myx <- base::subset(x,
                        as.Date(period) <= as.Date(startr)) %>%
        stats::aggregate(
                   cbind(m, E) ~ period + itime,
                   FUN = mean)

    myex <- reshape2::melt(
                          base::subset(myx,
                                       as.Date(period) <= as.Date(startr)) |>
                          dplyr::select(period, E, m),
                          id.vars = "period",
                          measure.vars = c("m", "E")
                           )
    g1 <- xyplot(E + m ~ as.Date(period),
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
                          panel.abline(
                              v = as.Date(startr),
                              lty = 4, col = 2),
                          data = list(startr = startr))
    g2 <- qq(variable ~ value,
             data = myex,
             xlab = "quantiles de densité apparente",
             ylab = "quantiles de densité attendue",
             aspect = 1,
             pch = 19,
             grid = T)

    cowplot::plot_grid(g1, g2, ncol = 2,
                       labels = c("(a)", "(b)"))
}

