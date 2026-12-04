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
##' @param kn nombre de noeuds pour la fonction de lissage
##' @param ... arguments supplémentaires passés aux fonctions en aval.
##' @return Une liste de classe `mm`, avec deux composantes:
##' * `$fitted.values`: le jeu de données ajusté par le modèle
##'     marginal, augmenté de la moyenne prédite et des bornes
##'     inférieure et supérieure de l'intervalle de crédibilité à
##'     95%.
##' * `$model` le modèle binomial négatif ajusté par la
##'     fonction `mgcv::gam` a été choisi pour estimer la tendance
##'     et son intervalle de crédibilité.
##' @importFrom dplyr filter select mutate
##' @importFrom mgcv gam s nb
##' @importFrom stats aggregate quantile
##' @keywords GAM
##' @export
mm.expected <- function(object, startr, kn = 6, ...){
    library(mgcv)
    lev <- levels(object$period)
    myd <- object %>%
        base::subset(!is.na(E) &
                     ## as.Date(period) > as.Date(startr) &
                     as.Date(period) < as.Date(rev(lev)[1])) %>%
        mutate(
            period = factor(as.character(period)),
            m = round(m),
            itime = itime - min(itime)
        ) %>%
        stats::aggregate(
                   cbind(m, E, n = 1) ~ period + itime,
                   FUN = sum)


    mrg <- gam(
        m ~ 1 + s(itime, fx = T, bs = "cr", k = kn) + offset(log(E)),
        family = nb(),
        data = myd
    )

    p <- predict(mrg, newdata = myd, type = "link", se.fit = TRUE)

    myd <- myd |>
        dplyr::mutate(
                   m = m / n,
                   E = E / n,
                   mu = exp(p$fit) / n,
                   lo = exp(p$fit - 1.96 * p$se.fit) / n,
                   hi = exp(p$fit + 1.96 * p$se.fit)  / n,
                   n = NULL
                   )

    attr(myd, "cleaned") <- attr(object, "cleaned")
    L <- list(
        fitted.values = myd,
        model = mrg
    )
    attr(L, which = "startr") <- startr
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
##' @param pch type de point pour les valeurs observées. Voir `?points`.
##' @param col couleur des points pour les valeurs observées.
##' @return Un objet graphique (grOb)
##' @importFrom graphics par
##' @importFrom grDevices extendrange grey
##' @importFrom lattice xyplot
##' @importFrom lattice panel.grid panel.xyplot llines lpoints lpolygon
##' @importFrom grid unit
##' @importFrom dplyr select
##' @importFrom dplyr mutate
##' @keywords lattice plot
##' @export
plot.fitted_mm <- function(x, y = NULL, log = FALSE, pch = 19, col = "darkblue", ...){
    library(lattice)
    myd <- x$fitted.values

    assign("X",
           as.Date(myd$period),
           envir = .GlobalEnv
           )
    assign("Y",
           myd$E,
           envir = .GlobalEnv
           )
    clean <- attr(myd, 'cleaned')
    lev <- levels(clean$period)
    xstartr <- attr(x, "startr")

    myk1 <- list(
        corner = c(0, 1), x = .01, y = .99,
        background = grey(.95),
        divide = 1,
        text = list(c(levels(clean$treatment),
                      expression(E[synth])), cex = .7),
        lines = list(lty = c(rep(1, 3), 3),
                     col = c(2:4, 1), size = 2, lwd = 2))


    myk <- list(
        corner = c(0, 1), x = .01, y = .99,
        background = grey(.95),
        divide = 1,
        title = "Densité relative",
        cex.title = .7,
        text = list(
            c(
                "observée",
                "prédite",
                'bande de confiance à 95%'
            ), cex = .8),
        lines = list(
            type = "b",
            lwd = c(0, 2, 12),
            lty = c(0, 1, 1),
            col = "darkblue",
            pch = c(pch, NA, NA),
            alpha = c(1, 1, .2))
        )

    formu <- if(log) log1p(m/E) ~ as.Date(period) else m/E ~ as.Date(period)

    Ylim <- if(log)
                log1p(
                    c(min(myd$lo / myd$E),
                      1.05 * max(myd$hi / myd$E),
                      min(myd$m / myd$E),
                      1.05 * max(myd$m  / myd$E))
                    )
            else
                    c(min(myd$lo / myd$E),
                      1.05 * max(myd$hi / myd$E),
                      min(myd$m / myd$E),
                      1.05 * max(myd$m  / myd$E))

    g2 <- lattice::xyplot(
                 formu,
                 data = myd,
                 ylim = extendrange(Ylim),
                 xlab = "",
                 ylab = if(!log)
                            "Densité relative"
                        else
                            "Densité relative (échelle log(x+1))",
                 scales = list(
                     x = list(
                         at = seq(
                             as.Date(lev[1]),
                             as.Date(rev(lev)[1]),
                             by = "8 weeks"),
                         rot = 30)),
                 key = myk,
                 panel = function(x, y, ...){
                     lattice::panel.grid()
                     lattice::panel.abline(h = if(log) log1p(1) else 1, lty = 4)
                     lattice::panel.abline(v = as.Date(xstartr),
                                           col = 2, lty = 4)
                     grid::grid.text(x = grid::unit(as.Date(xstartr), "native"),
                                     y = grid::unit(1, "npc") - grid::unit(1, "line"),
                                     label = "Début des lâchers de mâles stériles",
                                     gp = grid::gpar(cex = .8), hjust = -.05)
                     lattice::lpoints(x, y, pch = pch, col = col,...)
                     lattice::llines(x, if(log)
                                            log1p(myd$mu/myd$E)
                                        else
                                            myd$mu/myd$E,
                                     col = col, lwd = 2)
                     lattice::lpolygon(
                                  cbind(c(x, rev(x)),
                                        if(log)
                                            log1p(c(myd$lo/myd$E, rev(myd$hi/myd$E)))
                                        else
                                            c(myd$lo/myd$E, rev(myd$hi/myd$E))),
                                  col = col, alpha = .2, border = NA)
                 })

    g1 <- xyplot(
        m ~ as.Date(period),
        xlab = "",
        ylab = list(expression(italic(m)),
                    cex = .7),
        ylim = extendrange(c(0, max(tapply(clean$m,
                                           clean$period, mean)) * 2)),
        groups = treatment,
        panel = panel.superpose,
        col = 2:4,
        panel.groups = panel.average,
        horizontal = F,
        data = clean,
        scales = list(
            x = list(
                at = seq(
                    as.Date(lev)[1],
                    as.Date(rev(lev))[1],
                    by = '8 weeks'),
                labels = rep(" ",
                             length(seq(
                                 as.Date(lev)[1],
                                 as.Date(rev(lev))[1],
                                 by = '8 weeks'))
                             ))),
        key = myk1) +
        latticeExtra::layer(
                          panel.grid(),
                          under = TRUE) +
        latticeExtra::layer(
                          panel.abline(
                              v = as.Date(xstartr),
                              col = 2,
                              lty = 3,
                              lwd = 2
                          ),
                          data = list(xstartr = xstartr)
                      ) +
        latticeExtra::layer(
                          llines(
                              x = X, y = Y,
                              col = 1, lty = 3, lwd = 2)
                      )

    cowplot::plot_grid(
                 g1, g2, ncol = 1, rel_heights = c(10, 15),
                 labels = c("(a) Densités apparentes", "(b) Densité relative"),
                 label_size = 12)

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
        dplyr::select(itime, Ts, bi, bs) |>
        kableExtra::kable(
                        format = "html",
                        digits = 2,
                        align = 'c',
                        row.names = F,
                        col.names = c(
                            "Temps écoulé depuis le début des lâchers",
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
                                             " " = 2,
                                             "Crédibilité bayésienne (95%)" = 2
                                         )) %>%
                        kableExtra::kable_classic(.,
                                        full_width = T,
                                        html_font = "Cambria") |>
        print()
 }
