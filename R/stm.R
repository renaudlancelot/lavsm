##' @title Modèles spâtio-temporels
##' @description Méthode générique pour les modèles spâtio-temporels
##' @param  x un objet de classe pour laquelle il existe une méthode spécifique
##' @param ... objets éventuels de même classe.
##' @export
stm <- function(x, ...)
    UseMethod("stm", object = x)

##' @title Modèle spatio-temporel de densité relative
##' @description Méthode pour ajuster un modèle de Poisson
##'     spatio-temporel aux données de densité relative de classe
##'     `expected`, et prédire cette densité relative sur un raster
##'     spatial.
##' @param x un objet de classe pour laquelle il existe une méthode
##'     spécifique
##' @param ... objets éventuels de même classe
##' @param traps collection de points spatiaux (objet `sf`) avec les
##'     caractéristiques des pièges, y compris leurs coordonnées
##'     géographiques.
##' @param res resolution spatiale en mètres des  rasters de sortie.
##' @return une liste avec les compoantes suivantes:
##' * `mydata` le jeu de données utilisé par le modèle spatio-temporel,
##' * `smesh` la grille spatiale utilisée par le modèle spatio-temporel
##' * `tmesh` la grille temporelle utilisée par le modèle spatio-temporel
##' * `fit` le modèle spatio-temporel ajusté
##' * `m` pile de rasters géoréférencés de la densité relztive moyenne,
##' * `ll` pile de rasters géoréférencés de la borne infériure à 95% de la
##'   densité relative moyenne.
##' * `ul` pile de rasters géoréférencés de la borne supériure à 95% de la
##'   densité relative moyenne.
##' @export
stm.expected <- function(x, ..., traps, res = 50){
    Lx <- c(list(x), list(...))
    L <- fitstm(
        Lx = Lx,
        traps = traps
    )
    predstm(L, res = res)
}

##' @title Ajuste le modèle spatio-temporel de densité relative
##' @description Cette fonction ajoute les coordonnées spatiales aux
##'     données de densité apparente `m`, puis construit et ajusee le
##'     modèle de Poisson spatio-temporel avec la densité attendue
##'     comme variable d'exposition `E`. Le modèle est de type `121`:
##'     espace et temps non séparables . Il est ajusté avec l'approche
##'     SPDE sur une grille spatio-temporelle (smesk et tmesh)
##' @param Lx liste d'objet(s) de classe `expected`.
##' @param traps collection de points spatiaux (objet `sf`) avec les
##'     caractéristiques des pièges, y compris leurs coordonnées
##'     géographiques.
##' @return une liste
##' @details Fonction non exportée: usage interne.
##' @importFrom lubridate today
##' @importFrom dplyr mutate
##' @importFrom dplyr left_join
##' @importFrom dplyr join_by
##' @importFrom dplyr filter
##' @importFrom dplyr between
##' @importFrom sf st_coordinates
##' @importFrom sf st_crs
##' @importFrom methods as
##' @importFrom stats quantile
##' @importFrom fmesher fm_nonconvex_hull
##' @importFrom fmesher fm_mesh_2d
##' @importFrom fmesher fm_mesh_1d
##' @importFrom INLAspacetime stModel.define
##' @importFrom inlabru bru_obs
##' @importFrom inlabru bru
fitstm <- function(Lx, traps) {
  ## 1. Préparation des données spatio-temporelles
  MyD <- lapply(seq_along(Lx), function(x) {
      ## Nettoyage et extraction des coordonnées proprement avec sf
      traps_prep <- traps %>%
          dplyr::mutate(
                     fin = ifelse(is.na(fin), lubridate::today(), fin),
                     fin = as.Date(fin, origin = "1970-01-01")
                 )

    ## Extraction propre des coordonnées XY avant jointure
    coords <- sf::st_coordinates(traps_prep)
    traps_prep$X <- coords[, 1]
    traps_prep$Y <- coords[, 2]

    ## Jointure avec les données de la liste Lx
      q1 <- dplyr::left_join(traps_prep,
                             as.data.frame(Lx[[x]]),
                             by = dplyr::join_by(piege_id)) %>%
      dplyr::filter(dplyr::between(as.Date(period), debut, fin)) %>%
      dplyr::mutate(period = factor(as.character(period)))

    ## Gestion sécurisée du pas de temps (step)
    dlev <- as.Date(levels(q1$period))
    step <- if(length(dlev) > 1) as.numeric(dlev[2] - dlev[1]) else 1

    ## Agrégation des données
    myd <- stats::aggregate(
      cbind(m, E) ~ period + piege_id + X + Y,
      data = q1,
      FUN = mean,
      na.rm = TRUE
    ) %>%
      dplyr::mutate(
        m = round(m, 0),
        time = floor(as.numeric(as.Date(period) - min(as.Date(period))) / step)
      )

    return(myd)
  }) %>%
    do.call(rbind, .) %>%
    dplyr::mutate(period = factor(as.character(period)))



    ## Export dans l'environnement global (Optionnel, attention aux effets de bord)
    assign("MyData", MyD, envir = .GlobalEnv)

    ## 2. Construction des Meshs (Spatiale et Temporelle)
    ## Extraction des points uniques pour le Mesh
    coo <- unique(as.matrix(MyData[, c("X", "Y")]))

  ## Limites des prédictions (fmesher utilise sf si précisé)
  bnd <- fmesher::fm_nonconvex_hull(coo, resolution = c(100, 100))

  ## Mesh spatial
  smesh <- fmesher::fm_mesh_2d(
    boundary = bnd,
    max.edge = 150,
    cutoff = 50,
    crs = sf::st_crs("EPSG:2975")
    )
    ## Mesh temporel
    tmesh <- fmesher::fm_mesh_1d(loc = 0:max(MyData$time))
    ## Option à passer à inlabru / INLA selon la structure de votre
    ## fonction fitstm
    ## Intégrez ces options dans votre appel de modèle (souvent via
    ## l'argument `options` de bru)
    ## 3. Définition du modèle Spatio-Temporel INLA
    stmodel <- INLAspacetime::stModel.define(
                                  smesh = smesh,
                                  tmesh = tmesh,
                                  model = '121',
                                  useINLAprecomp = FALSE,
                                  control.priors = list(
                                      prs = c(500, 0.1),
                                      prt = c(6, 0.05),
                                      psigma = c(2, 0.05),
                                      constr = TRUE
                                  )
                              )
    ## 4. Formule des composantes pour inlabru
    ## On définit explicitement l'Intercept et le champ spatio-temporel (field)
    components <- ~ 1 + field(
                            main = list(
                                space = cbind(X, Y),
                                time = time),
                            model = stmodel
                        )

    ## 5. Définition du modèle d'observation (Likelihood) Note : E = E
    ## associe l'effort de capture comme 'exposure' pour la loi de
    ## Poisson
    data_model <- inlabru::bru_obs(
                               formula = m ~ 1 + field,
                               family = "poisson",
                               E = E,
                               control.family = list(link = "log"),
                               data = MyData
                           )
    ## 6. Ajustement du modèle avec inlabru
    fit <- inlabru::bru(
                        components,
                        data_model
                    )

    return(
        list(
            mydata = MyData,
            fit = fit,
            smesh = smesh,
            tmesh = tmesh
        )
    )
}


##' @title Prédit la densité relative.
##' @description Cette fonction prédit la densité relative et les
##'     statistiques associées sur une pile de rasters géoréférencés
##'     couvrant la zone d'étude.
##' @param L liste renvoyée par la fonction `fitstm
##' @param res résolution spatiale en mètres des rasters de sortie.
##' @details Fonction non exporté: usage interne.
##' @importFrom fmesher fm_vertices
##' @importFrom terra ext rast crds predict
##' @importFrom fields Tps
##' @importFrom sf st_coordinates
##' @importFrom stats predict
predstm <- function(L, res){
  # 1. Extraction des sommets de la grille spatiale (sf)
  vrt <- fmesher::fm_vertices(L$smesh, format = "sf")

  # 2. Création du raster cible avec 'terra' (remplace raster::raster)
  # L'étendue est calculée directement depuis l'objet sf
  ext_vrt <- terra::ext(vrt)
  r <- terra::rast(ext_vrt, res = res, crs = "EPSG:2975")

  # 3. Récupération des prédictions du modèle
  pred <- predict(L$fit)

  # 4. Extraction des coordonnées des sommets pour l'interpolation TPS
  xy_vrt <- sf::st_coordinates(vrt)[, 1:2]

  # Coordonnées des centres des cellules du raster pour la prédiction TPS
  XY_raster <- terra::crds(r)

  # Initialisation des listes pour stocker les rasters par pas de temps
  Lo <- Hi <- M <- list()

  # 5. Boucle temporelle (correction de L$tmesh$n)
  for(i in 1:L$tmesh$n){
    # Calcul des indices du vecteur long
    start <- 1 + (i - 1) * L$smesh$n
    end <- start + L$smesh$n - 1

    # Extraction des statistiques pour le pas de temps i
    val_mean <- pred$Predictor$mean[start:end]
    val_lo   <- pred$Predictor$q0.025[start:end]
    val_hi   <- pred$Predictor$q0.975[start:end]

    # 6. Interpolation par Splines Plaquées (fields::Tps)
    # On ajuste le modèle directement sur les sommets de la grille
    tpsi  <- fields::Tps(xy_vrt, val_mean)
    tpslo <- fields::Tps(xy_vrt, val_lo)
    tpshi <- fields::Tps(xy_vrt, val_hi)

    # 7. Prédiction sur la grille du raster et stockage
    M[[i]]  <- terra::predict(r, tpsi)
    Lo[[i]] <- terra::predict(r, tpslo)
    Hi[[i]] <- terra::predict(r, tpshi)
  }

  # 8. Renvoi des résultats sous forme de SpatRaster 'terra' (remplace stack)
  list(
    mydata = L$mydata,
    smesh  = L$smesh,
    tmesh  = L$tmesh,
    fit    = L$fit,
    m      = terra::rast(M),
    ll     = terra::rast(Lo),
    ul     = terra::rast(Hi)
  )
}
