
##' @title {Densité attendue}
##' @description Estime la densité attendue à l'aide d'un modèle des
##'     moindres carrés généralisés.
##' @param clean de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param startr date de début des lâchers de mâles stériles, sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @param ... Arguments supplémentaires passés aux fonctions en aval.
##' @return Un objet de classe `expected`, héritant de la classe
##'     `data.frame`, avec 4 colonnes * `period` vecteur de dates de
##'     début de période sous la forme d'un facteur au format
##'     "yyyy-mm-dd".  * `m^ vecteur numérique de densités apparentes.
##'     * `E` vecteur numérique de densités attendues.  * `n` vecteur
##'     numérique du nombre de sessions de capture * `itime` vecteur
##'     numérique d'indicateurs temporels.
##' @details La densité attendue est estimée par la fonction
##'     `nlme::gls' (moindres carrés généralisés). Un décalage d'ordre
##'     1 ou 2 est recherché à l'aide de la fonction
##'     d'auto-corrélation `stats::acf`
##' @keywords exposition
##' @importFrom dplyr filter
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom stats aggregate
##' @importFrom stats acf
##' @importFrom stats predict
##' @importFrom nlme gls
##' @importFrom nlme varPower
##' @export
expected <- function(clean, startr, ...){
    lev <- levels(clean$period)
    step <- as.numeric(as.Date(lev[2]) - as.Date(lev[1]))
    ttt <- levels(clean$treatment)
    treated <- ttt[1]
    myd <- data.frame(
        period = factor(levels(clean$period))) |>
        dplyr::mutate(
                   y = tapply(clean$m[clean$treatment == treated],
                              clean$period[clean$treatment == treated],
                              mean),
                   y1 = tapply(clean$m[clean$treatment == "control1"],
                               clean$period[clean$treatment == "control1"],
                               mean),
                   y2 = tapply(clean$m[clean$treatment == "control2"],
                               clean$period[clean$treatment == "control2"],
                               mean)
               )
    fm <- nlme::gls(y ~ y1 + y2,
                    weights = nlme::varPower(form = ~ fitted(.)),
                    data  = subset(myd, as.Date(period) <= as.Date(startr)))
    p <- predict(fm, myd)
    myd$E <- p
    ## ajoute les données
    mydf <- dplyr::left_join(
                       dplyr::filter(clean,
                                     treatment ==  treated ),
                       myd,
                       by = dplyr::join_by(period)) |>
        ## stats::aggregate(
        ##            cbind(m, E, n = 1) ~ period,
        ##            FUN = sum) |>
        ## Index pour le temps
        dplyr::mutate(
            itime = as.numeric(as.Date(period) - as.Date(lev[1])) / step
            )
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
    myex <- reshape2::melt(x |>
                           dplyr::select(period, E, m),
                           id.vars = "period",
                           measure.vars = c("m", "E")
                           )
    g1 <- lattice::xyplot(E + m ~ as.Date(period),
                          type = 'l',
                          data = x,
                          grid = T,
                          xlab = "",
                          ylab = "densités",
                          auto.key = T) +
        latticeExtra::layer(
                          lattice::panel.abline(
                                       v = as.Date(startr),
                                       lty = 4, col = 2),
                          data = list(startr = startr))
    g2 <- qq(variable ~ value,
             data = myex,
             subset = as.Date(period) <= as.Date(startr),
             xlab = "quantiles de densité apparente",
             ylab = "quantiles de densité attendue",
             pch = 19) +
        latticeExtra::layer(panel.abline(c(0,1)))
    cowplot::plot_grid(g1, g2, ncol = 2,
                       labels = c("(a)", "(b)"))
}

