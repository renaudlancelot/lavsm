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
expected <- function(clean, startr, fam = "nb", ...) {
    library(MuMIn)
    library(dplyr)
    library(mgcv) # Ajout pour les B-splines cycliques

    ## 1. Gestion des niveaux et des dates
    ttt <- levels(factor(as.character(clean$treatment)))
    treated <- ttt[1]
    lev <- levels(factor(clean$period))
    stepd <- as.numeric(as.Date(lev[2]) - as.Date(lev[1]))

    w <- min(which(as.Date(lev) > as.Date(startr))) - 1

    ## Sécurisation de l'index pré-traitement
    if(w < 3)
        stop(paste0("Pas assez de périodes pré-traitement pour modéliser.",
                    " (", w, ")"))

    ## 2. Agrégation de la zone traitée
    clean_treated <- subset(clean, treatment == treated)
    myY <- tapply(clean_treated$m,
                  factor(clean_treated$period, levels = lev),
                  sum, na.rm = TRUE)
    Ntraps_period <- tapply(
        clean_treated$piege_id,
        factor(clean_treated$period, levels = lev),
        function(x) length(unique(x[!is.na(x)]))
    )

    Ntraps = max(Ntraps_period)

    deplaces <- dplyr::filter(
                           traps,
                           debut > as.Date(lev)[1] |
                           fin < as.Date(rev(lev))[1]
                       ) %>%
        select(piege_id)

    ## 3. Préparation des prédicteurs avec remplacement par B-spline cyclique
    mypreds <- function(ctrl) {
        sub_clean <- subset(clean,
                            grepl(ctrl, treatment) & !(piege_id %in% deplaces)) %>%
            mutate(
                trap = as.character(piege_id),
                period_f = factor(period, levels = lev),
                ## Position dans l'année (1 à 366) pour la cyclicité hebdomadaire
                m_annee = as.numeric(format(as.Date(period), "%j")) / 30.44
            )

        ## Remplacement de 'm' par sa prédiction B-spline cyclique pour chaque piège
        ## sub_clean <- sub_clean %>%
        ##     group_by(trap) ## %>%
            ## mutate(
            ##     m_smooth = {
            ##         ## Sécurité : on vérifie qu'il y a assez de points
            ##         ## non-NA pour ajuster la spline
            ##         valid <- !is.na(m)
            ##         if (sum(valid) >= 6 && length(unique(m_annee[valid])) >= 6) {
            ##             ## Ajustement GAM cyclique
            ##             mod <- tryCatch(
            ##                 gam(m ~ s(m_annee,
            ##                           bs = "cc",
            ##                           k = min(10, length(unique(m_annee[valid])) - 1)),
            ##                     data = pick(everything()),
            ##                     family = poisson,
            ##                     knots = list(m_annee = c(0, 12))),
            ##                 error = function(e) NULL
            ##             )
            ##             if (!is.null(mod)) {
            ##                 preds <- as.numeric(
            ##                     predict(mod, newdata = pick(everything()), type = "response")
            ##                 )
            ##                 ## Plancher au minimum observé non-nul du piège si besoin
            ##                 min_obs <- min(m[m > 0], na.rm = TRUE)
            ##                 if (is.finite(min_obs)) pmax(preds, min_obs) else preds
            ##             } else {
            ##                 m # Fallback sur les données brutes si la convergence échoue
            ##             }
            ##         } else {
            ##             m
            ##         }
            ##     }
            ## ) %>%
            ## ungroup()

        ## Calcul de la matrice sur m_smooth au lieu de m
        myX_full <- tapply(
            sub_clean$m,
            list(sub_clean$period_f, sub_clean$trap),
            function(x) log(mean(x, na.rm = TRUE))
        ) %>%
            as.data.frame() %>%
            mutate(across(everything(), lag, .names = "{.col}_L1")) %>%
            slice(-1)

        ## Filtrage basé uniquement sur les périodes strictement pré-traitement
        sub_X <- myX_full[1:(w-1), , drop = FALSE]

        variances <- apply(sub_X, 2, sd, na.rm = TRUE)
        no_na_full <- apply(myX_full, 2, function(x) !any(is.na(x)))

        good_traps <- names(variances)[!is.na(variances) & variances > 0 & no_na_full]

        if (length(good_traps) > 1) {
            doublons <- duplicated(t(sub_X[, good_traps, drop = FALSE]))
            good_traps <- good_traps[!doublons]
        }

        out <- myX_full[, good_traps, drop = FALSE]
        out$period <- rownames(out)
        return(out)
    }

    ## 4. Application sur chaque contrôle
    ctrls <- c("control1", "control2")
    MyPreds <- lapply(ctrls, function(ctrl_name) {
        mypreds(ctrl = ctrl_name)
    })

    ## 5. Assemblage et sélection des variables
    y_df <- data.frame(
        period = names(myY)[-1],
        y = as.vector(myY[-1]),
        Ntraps = as.vector(Ntraps_period[-1]),
        stringsAsFactors = FALSE
    )

    myX <- left_join(MyPreds[[1]], MyPreds[[2]], by = "period") %>%
        left_join(y_df, by = "period")


    myX1 <- subset(myX, as.Date(period) <= as.Date(startr))

    pred_cols <- setdiff(colnames(myX1), c("period", "y", "Ntraps"))
    k <- min(floor(w/2) - 1, max(1, floor(length(pred_cols)/2)), Ntraps)

    y_transformed <- log(myX1$y / myX1$Ntraps)

    cors <- sapply(myX1[, pred_cols, drop = FALSE], function(x) {
        cor(x, y_transformed, method = "pearson", use = "complete.obs")
    })
    cors <- sort(abs(cors[!is.na(cors)]), decreasing = TRUE)
    top_preds <- names(cors)[seq_len(min(k, length(cors)))]

    if (length(top_preds[-1]) == 0)
        stop("Aucun prédicteur valide trouvé.")

    form <- as.formula(paste("y ~",
                             paste(top_preds[-1], collapse = " + "), "+ offset(log(Ntraps))"))

    ## 6. Modélisation et dredge
    fm <- switch(
        fam,
        "nb" = MASS::glm.nb(form, na.action = na.fail, data = myX1),
        "poisson" = glm(form, family = poisson, na.action = na.fail, data = myX1)
    )

    mydredge <- MuMIn::dredge(
                           fm,
                           fixed = "offset(log(Ntraps))",
                           m.lim = c(2, k),
                           rank = "AICc",
                           evaluate = FALSE)

    mydredge.OK <- lapply(mydredge, function(x) {
        avertissements <- NULL
        mod <- withCallingHandlers(
            tryCatch(eval(x), error = function(e) NULL),
            warning = function(w) {
                avertissements <<- c(avertissements, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        if (is.null(mod) || any(
                                grepl("converge|Hessian|iteration",
                                      avertissements,
                                      ignore.case = TRUE))) {
            return(NULL)
        }
        return(mod)
    })
    mydredge.OK <- Filter(Negate(is.null), mydredge.OK)
    if(length(mydredge.OK) == 0)
        stop("Aucun modèle n'a convergé sans avertissement critique.")

    ## 7. Sélection, averaging sécurisé et prédiction
    selection <- MuMIn::model.sel(mydredge.OK)
    top_models <- subset(selection, delta < 7)

    if (nrow(top_models) > 1) {
        best_mod <- MuMIn::model.avg(selection, subset = delta < 7)
        print(MuMIn::sw(best_mod))
    } else {
        best_mod <- MuMIn::get.models(selection, 1)[[1]]
        message("Un seul modèle retenu (delta < 7) : model averaging non appliqué.")
    }

    E <- predict(best_mod, newdata = myX, type = "response") / myX$Ntraps
    myd <- data.frame(E = as.numeric(E), period = factor(myX$period, levels = lev))

    mydf <- left_join(clean_treated, myd, by = "period") %>%
        mutate(itime = as.numeric(as.Date(period) - as.Date(lev[1])) / stepd) %>%
        filter(!is.na(E),
               E > .1)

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

