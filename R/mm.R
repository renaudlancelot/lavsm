##' @title {Modèle marginal}
##' @description Ajuste un modèle marginal de la densité relative
##'     d'une popalation de moustiques à partir des données de
##'     monitoring.
##' @param object un objet d'une classse pour laqueekke une méthode
##'     `mm` à été écrite-
##' @param ... arguments supplémentaires passés aux méthodes
##'     spécifiques`.
##' @export
mm <- function(object, ...){
    UseMethod("mm", object)
}


##' @title Modèle marginal de densité relative
##' @description Ajuste un modèle marginal aux données de densité
##'     relative de classe `expected`, ouptut de la fonction
##'     éponyme. Rappel: un modélè est dit marginal quand sa variance
##'     est considérée uniquement comme un facteur de nuisance.
##' @param object de classe `expected`.
##' @param ... arguments supplémentaires passés aux fonctions en aval.
##' @param startr date de début des lâchers de mâles stériles, sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @return Une liste de classe `mm`, avec deux composantes: *
##'     5fitted.values`: le jeu de données ajsuté par le modèle
##'     marginal, augmenté de la moyenne présite et des bornes
##'     inférieures et supérieures de l'intervalle de crédibilité à
##'     95%.  * `$model` le modèle binomial négatif ajusté par la
##'     fonction `INLA::inla`.
##' @details Le modàle utilisé a été choisi pour estimer la tendance
##'     et son intervalle de confiance, sans être trop sensible aux
##'     variations à court terme de la densité relative liées au
##'     décalage des dynamiques des populations de moustiques des
##'     sites traité et témoins. (1) Moyenne et variance générales
##'     modélisés par une distribution binomiale négative. (2)
##'     Tendance temporelle lissée par une fonction B-spline acarche aléatoire d'ordre 2.
##' @importFrom dplyr filter
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom INLA inla
##' @importFrom splines bs
##' @keywords negative binomial
##' @export
mm.expected <- function(object, ..., startr){
    ## modèle
    ## k <- with(base::subset(object,
    ##                        as.Date(period) <= as.Date(startr)),
    ##           sum(E) / sum(m)
    ##           )
    ## myd <- base::subset(object,
    ##                     as.Date(period) >= as.Date(startr)) |>
    ##     dplyr::mutate(
    ##                itime = itime - min(itime),
    ##                period = factor(as.character(period))
    ##            )
    library(splines)
    kn <- quantile(object$itime, probs = seq(.25, .75, .25))
    mrg <- INLA::inla(
                     m ~ - 1 + bs(itime, knots = kn) + f(itime, model = "rw2", constr=F),
                     family = "nbinomial",
                     E = E,
                     data = object,
                     control.family = list(
                         link = "log"
                     ),
                     control.predictor = list(
                         compute = TRUE,
                         link = 1)
                 )
    myd <- object |>
        dplyr::mutate(
                   mu = mrg$summary.fitted.values$mean,
                   lo = mrg$summary.fitted.values$"0.025quant",
                   hi = mrg$summary.fitted.values$"0.975quant"
               )
    L <- list(
        fitted.values = myd,
        model = mrg
    )
    class(L) <- c("fitted_mm", class(L))
    return(L)
}


##' @title Résumé numérique du modèle marginal
##' @description Cette fonction est un simple raccourci pour la
##'     méthode summary pour les objets de classe `inla`.
##' @param object de classe `expected`.
##' @param ... arguments supplémentaires passés aux fonctions en aval.
##'     inférieures et supérieures de l'intervalle de crédibilité à
##'     95%.  * `$model` le modèle binomial négatif ajusté par la
##'     fonction `INLA::inla`.
##' @keywords INLA
##' @export
summary.fitted_mm <- function(object, ...){
    x <- object$model
    summary(x)
}


##' @title Graphe des valeurs observées et prédites
##' @description Cette fonction trace le graphe des valeurs observées
##'     et prédites par un modèle bayésien marginal de densité
##'     relative ajusté avec la fonction `mm`. L'intervalle de
##'     crébilité à 95% des valeurs prédites ett également affiché, ce
##'     qui permet de tirer des conclusions sans faire de test.
##' @param object de classe `mm`, output de la fonction éponyme.
##' @param ... arguments supplémentaires passés aux fonctions en aval.
##' @param startr date de début des lâchers de mâles stériles, sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @param pch type de point pour les valeurs observées. Voir `?points`.
##' @param col couleur des points pour les valeurs observées.
##' @return Un objet graphique (grOb)
##' @importFrom graphics par
##' @importFrom grDevices extendrange grey
##' @importFrom lattice xyplot
##' @importFrom lattice panel.grid
##' @importFrom lattice panel.xyplot
##' @importFrom lattice llines
##' @importFrom lattice lpolygon
##' @importFrom grid gpar
##' @importFrom grid grid.text
##' @importFrom grid unit
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @importFrom INLA inla
##' @keywords lattice plot
##' @export
plot.fitted_mm <- function(x, y = NULL, pch = 19, col = grey(.5), ..., startr){
    myd <- x$fitted.values

    myk <- list(
        space = "top",
        background = grey(.95),
        divide = 1,
        title = "Densités relatives",
        cex.title = .8,
        text = list(
            c(
                "observée",
                "prédite",
                'bande de crédibilité à 95%'
            )),
        lines = list(
            type = "b",
            lwd = c(1, 2, 15),
            lty = c(0, 1, 1),
            col = c(4, 3, 3),
            pch = c(pch, NA, NA)))

    lattice::xyplot(
                 m / E ~ as.Date(period),
                 data = myd,
                 ylim = extendrange(
                     c(min(myd$hi), max(myd$hi),
                       min(myd$m / myd$E),
                       max(myd$m / myd$E))),
           xlab = "Temps depuis le début du suivi",
           ylab = "Densité relative",
           type = 'p',
           pch = pch,
           key = myk,
           panel = function(x, y, ...){
               lattice::panel.grid()
               lattice::panel.abline(h = 1, lty = 4)
               lattice::panel.abline(v = as.Date(startr),
                                     col = 2, lty = 4)
               grid::grid.text(x = grid::unit(as.Date(startr), "native"),
                              y = grid::unit(1, "npc") - grid::unit(1, "line"),
                              label = "Début des lâchers de mâles stérilrd",
                              gp = grid::gpar(cex = .8), hjust = -.05)
               lattice::panel.xyplot(x, y, ...)
               lattice::llines(x, myd$mu, col = 3, lwd = 2)
               lattice::lpolygon(
                            cbind(c(x, rev(x)),
                                  c(myd$lo, rev(myd$hi))),
                            col = 3, alpha = .25, border = NA)
           })
}


##' @title Tableau au format HTML
##' @description Tableau
##' @param object Objet utilisé pour faire le tableau.
##' @param ... arguments supplémentaires passés aux fonctions en aval.
##' @export
tabul <- function(object, ...){
    UseMethod("tabul", object)
}


##' @title Tableau du taux de suppression
##' @description Cette fonction trace le tableau du taux de
##'     supprresion d'une population de moustiques exposée à la TIS
##'     renforcée, à partir des densités relatives prédites par un
##'     modèle bayésien marginal ajusté avec la fonction
##'     `mm`. L'intervalle de crébilité à 95% des valeurs prédites ett
##'     également affiché, ce qui permet de tirer des conclusions sans
##'     faire de test.
##' @param object de classe `mm`, output de la fonction éponyme.
##' @param ... arguments supplémentaires passés aux fonctions en aval.
##' @param startr date de début des lâchers de mâles stériles, sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @return Un objet graphique (grOb).
##' @details La densité relative doit être **standardisée** pour être
##'     interprêtable comme un taux de suppression. Cette
##'     standardisation est faite en deux étpaes: (1) Construction
##'     d'un témoin synthétique, conçu de telle sorte que la densité
##'     attendue soit le plus proche possible de la densité apparente
##'     avant le début des lâchers de mâles stériles. (2) Apres
##'     ajustement du modèle marginal, fait pour estimer la tendance
##'     plutôt que les variations saisonnières, considérables avec les
##'     moustiques _Aedes_, on ramène la densité prédite à 1 à $t_0$
##'     (début des lâchers).
##' @importFrom kableExtra kable
##' @importFrom kableExtra add_header_above
##' @importFrom kableExtra kable_classic
##' @keywords tabulate
##' @export
tabul.fitted_mm <- function(object, ..., startr){
    myd <- object$fitted.values |>
        base::subset(
                   as.Date(period) >= as.Date(startr)
               ) |>
        dplyr::mutate(
                   itime = itime - min(itime),
                   mu = mu / mu[1],
                   lo = lo / mu[1],
                   hi = hi / mu[1],
                   Ts = 1 - mu,
                   bi = 1 - hi,
                   bs = 1 - lo) |>
        dplyr::select(itime, n, Ts, bi, bs) |>
        kableExtra::kable(
                        format = "html",
                        digits = 2,
                        align = 'c',
                        row.names = F,
                        col.names = c(
                            "Temps écoulé depuis le début des lâchers",
                            "Nombre de sessions de captures",
                            "Taux de suppression estimé",
                            "Borne inférieure",
                            "Borne supérieure"),
                    caption = paste0(
                        "Taux de suppression estimé par le ",
                        "modèle marginal bayésien de densité relative ",
                        "des populations de moustiques (_Aedes albopictus_) exposées ",
                        "à un programme de TIS renforcée par l'utiliation d'un ",
                        "inhibiteur de la croissance larvaire : le pyriproxyfène.")) %>%
                        add_header_above(.,
                                         header = c(
                                             " " = 3,
                                             "Crédibilité bayésienne (95%)" = 2
                                         )) %>%
                        kableExtra::kable_classic(.,
                                        full_width = T,
                                        html_font = "Cambria") |>
        print()
 }
