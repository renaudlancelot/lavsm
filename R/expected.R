
##' @title {Densité attendue}
##' @description Estime la densité attendue par moyennage multi-modèles
##' @param clean de classe `cleaned` héritant de la classe
##'     `data.frame`, output de la fonction `lavsd::cleansd`-
##' @param mytraps tableau des pièges, exporté du package `lavsd`.
##' @param startr date de début des lâchers de mâles stériles, sous la
##'     forme d'une chaîne de caractères au format "yyyy-mm-dd".
##' @param fam = c("poisson", "nb") famille des GLM utilisés pour le
##'     moyennage multi-modèles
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
##'     `piedict` appliquée au résultat de `MuMIn::mod.avg`.
##' @keywords exposition
##' @importFrom dplyr filter select mutate left_join join_by
##' @importFrom stats aggregate predict fitted
##' @importFrom MuMIn dredge model.sel model.avg sw get.models
##' @export
expected <- function(
    clean,
    mytraps = traps,
    startr,
    method = c("glmnet", "dredge"),
    fam = c("poisson", "nb"),
    treated_label = NULL,
    ctrls = c("control1", "control2"),
    alpha = 0.5,
    drop_top2_weekly = TRUE,
    ...
) {
  method <- match.arg(method)
  fam <- match.arg(fam)

  ## Vérification des packages requis
  req_pkgs <- c("dplyr", "tibble", "sf")
  if (method == "dredge") req_pkgs <- c(req_pkgs, "MASS", "MuMIn")
  if (method == "glmnet") req_pkgs <- c(req_pkgs, "glmnet")

  missing_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop("Packages manquants : ", paste(missing_pkgs, collapse = ", "))
  }

  ## Nettoyage initial des colonnes
  clean <- clean |>
    dplyr::mutate(
      trap = as.character(piege_id),
      piege_id = NULL,
      period = as.character(period),
      treatment = as.character(treatment)
    )

  ## 1. Gestion des niveaux de traitement et des dates
  ttt <- sort(unique(clean$treatment))
  treated <- if (!is.null(treated_label)) {
                 if (!(treated_label %in% ttt))
                     stop("Le label 'treated_label' est introuvable dans clean$treatment.")
    treated_label
  } else {
    ttt[1]
  }

  lev <- as.character(sort(unique(as.Date(clean$period))))
  if (length(lev) < 2)
      stop("Il faut au moins deux périodes distinctes dans les données.")

  stepd <- as.numeric(as.Date(lev[2]) - as.Date(lev[1]))

  after_start <- which(as.Date(lev) > as.Date(startr))
  if (length(after_start) == 0) stop("Aucune période trouvée après 'startr'.")
  w <- min(after_start) - 1

  if (w < 3) {
    stop(paste0("Pas assez de périodes pré-traitement pour modéliser (w = ", w, ", minimum requis = 3)."))
  }

  ## 2. Agrégation de la zone traitée
  clean_treated <- subset(clean, treatment == treated)
  if (nrow(clean_treated) == 0) stop("Aucune observation trouvée pour le groupe traité : ", treated)

  myY <- tapply(clean_treated$m, factor(clean_treated$period, levels = lev), sum, na.rm = TRUE)
  myY[is.na(myY)] <- 0

  Ntraps_period <- tapply(
    clean_treated$trap,
    factor(clean_treated$period, levels = lev),
    function(x) length(unique(x[!is.na(x)]))
  )
  Ntraps_period[is.na(Ntraps_period)] <- 0
  Ntraps <- max(Ntraps_period)

  ## 3. Extraction sécurisée des pièges déplacés
  deplaces <- if (stepd == 7 && !is.null(mytraps)) {
    sf::st_drop_geometry(mytraps) |>
      dplyr::filter(as.Date(debut) > as.Date(lev)[1]) |>
      dplyr::pull(piege_id) |>
      as.character()
  } else {
    character(0)
  }

  ## 4. Construction des prédicteurs (pièges témoins + lags d'ordre 1)
  mypreds <- function(ctrl) {
    sub_clean <- subset(clean, grepl(ctrl, treatment) & !(trap %in% deplaces))
    if(nrow(sub_clean) == 0)
        stop(paste0("Aucune donnée valide pour le contrôle : ", ctrl))

    mat <- tapply(
      sub_clean$m,
      list(factor(sub_clean$period, levels = lev), sub_clean$trap),
      function(x) sqrt(mean(x, na.rm = TRUE))
    )

    myX_full <- as.data.frame(mat) |>
      tibble::rownames_to_column("period") |>
      dplyr::mutate(dplyr::across(-period, dplyr::lag, .names = "{.col}_L1")) |>
      dplyr::slice(-1)

    ## Noms de colonnes R syntaxiquement valides
    colnames(myX_full)[-1] <- make.names(colnames(myX_full)[-1], unique = TRUE)

    sub_X <- myX_full[1:(w - 1), -1, drop = FALSE]
    full_X_num <- myX_full[, -1, drop = FALSE]

    variances <- apply(sub_X, 2, sd, na.rm = TRUE)
    no_na_full <- apply(full_X_num, 2, function(x) !any(is.na(x)))
    good_traps <- names(variances)[!is.na(variances) & variances > 0 & no_na_full]

    if (length(good_traps) > 1) {
      doublons <- duplicated(t(sub_X[, good_traps, drop = FALSE]))
      good_traps <- good_traps[!doublons]
    }

    myX_full[, c("period", good_traps), drop = FALSE]
  }

  MyPreds <- lapply(ctrls, mypreds)

  ## 5. Assemblage de la matrice complète (pré + post traitement)
  y_df <- data.frame(
    period = names(myY)[-1],
    y = as.vector(myY[-1]),
    Ntraps = as.vector(Ntraps_period[-1]),
    stringsAsFactors = FALSE
  )

  myX <- Reduce(function(x, y) dplyr::left_join(x, y, by = "period"), MyPreds) |>
    dplyr::left_join(y_df, by = "period")

  ## Jeu d'entraînement : avant ou égal à startr avec au moins 1 piège actif
  myX1 <- subset(myX, as.Date(period) <= as.Date(startr) & Ntraps > 0)
  pred_cols <- setdiff(colnames(myX1), c("period", "y", "Ntraps"))

  if(length(pred_cols) == 0)
      stop("Aucun prédicteur valide disponible après filtrage.")

  ## 6. Modélisation et prédiction selon la méthode choisie
  if (method == "glmnet") {
    if (length(pred_cols) < 2) {
      stop("glmnet nécessite au moins 2 prédicteurs valides. Utilisez method = 'dredge'.")
    }

    X_train <- as.matrix(myX1[, pred_cols, drop = FALSE])
    y_train <- myX1$y
    offset_train <- log(myX1$Ntraps)

    X_all <- as.matrix(myX[, pred_cols, drop = FALSE])
    # Sécurisation si Ntraps == 0 en période post-traitement
    safe_Ntraps_all <- ifelse(myX$Ntraps > 0, myX$Ntraps, 1)
    offset_all <- log(safe_Ntraps_all)

    set.seed(1961)
    best_mod <- glmnet::cv.glmnet(
                            x = X_train,
                            y = y_train,
                            family = "poisson",
                            offset = offset_train,
                            alpha = alpha,
                            nfolds = nrow(X_train),
                            grouped = FALSE
                        )

    pred_counts <- as.numeric(
        predict(best_mod,
                newx = X_all,
                newoffset = offset_all,
                s = "lambda.min",
                type = "response") / exp(offset_all)
    )
    pred_counts[myX$Ntraps == 0] <- NA_real_

  } else
      if (method == "dredge") {
          k <- min(w - 2, max(1, floor(length(pred_cols) / 2)), Ntraps)
          y_transformed <- log((myX1$y + 0.5) / myX1$Ntraps)

          cors <- sapply(myX1[, pred_cols, drop = FALSE], function(x) {
              cor(x, y_transformed, method = "pearson", use = "complete.obs")
          })
          cors <- sort(abs(cors[!is.na(cors)]), decreasing = TRUE)
          selected_preds <- names(cors)[seq_len(min(k, length(cors)))]

          if(length(selected_preds) == 0)
              stop("Aucun prédicteur valide retenu pour la formule.")

          form <- as.formula(
              paste("y ~",
                    paste(selected_preds, collapse = " + "),
                    "+ offset(log(Ntraps))")
          )

          fm <- switch(
              fam,
              "nb" = MASS::glm.nb(form, na.action = na.fail, data = myX1),
              "poisson" = glm(form, family = poisson, na.action = na.fail, data = myX1)
    )

          n_avail <- length(selected_preds)
          min_terms <- min(max(1, n_avail - 3), n_avail)
          max_terms <- n_avail

          mydredge <- MuMIn::dredge(
                                 fm,
                                 fixed = "offset(log(Ntraps))",
                                 m.lim = c(min_terms, max_terms),
                                 rank = "AICc",
                                 evaluate = FALSE
                             )

          mydredge.OK <- lapply(
              mydredge,
              function(x) {
                  avertissements <- NULL
                  mod <- withCallingHandlers(
                      tryCatch(eval(x), error = function(e) NULL),
                      warning = function(u) {
                          avertissements <<- c(avertissements,
                                               conditionMessage(u))
                          invokeRestart("muffleWarning")
                      }
                  )
                  if (is.null(mod) ||
                      any(grepl("converge|Hessian|iteration",
                                avertissements,
                                ignore.case = TRUE))) {
                      return(NULL)
                  }
                  mod
              })

          mydredge.OK <- Filter(Negate(is.null), mydredge.OK)
          if (length(mydredge.OK) == 0)
              stop("Aucun modèle n'a convergé sans avertissement critique.")

          selection <- MuMIn::model.sel(mydredge.OK)
          top_models <- subset(selection, delta < 7)

          if (nrow(top_models) > 1) {
              best_mod <- MuMIn::model.avg(selection, subset = delta < 7)
              print(MuMIn::sw(best_mod))
              pred_counts <- exp(predict(best_mod,
                                         newdata = myX,
                                         type = "link",
                                         full = TRUE))
          } else {
              best_mod <- MuMIn::get.models(selection, 1)[[1]]
              message("Un seul modèle retenu (delta < 7) : model averaging non appliqué.")
              pred_counts <- predict(best_mod,
                                     newdata = myX,
                                     type = "response")
          }
          pred_counts[myX$Ntraps == 0] <- NA_real_
      }

  ## 7. Formatage de la sortie finale
  E <- as.numeric(pred_counts)
  myd <- data.frame(
      E = E,
      period = as.character(myX$period),
      stringsAsFactors = FALSE
  )

  mydf <- dplyr::left_join(clean_treated, myd, by = "period") |>
    dplyr::mutate(
      period = factor(period, levels = lev),
      itime = as.numeric(as.Date(as.character(period)) - as.Date(lev[1])) / stepd
    ) |>
    dplyr::filter(!is.na(E), E > 0.1)

  attr(mydf, "cleaned") <- clean
  attr(mydf, "model") <- best_mod
  attr(mydf, "method") <- method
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

