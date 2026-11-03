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
##' @return Une liste de classe `stm` avec les compoantes suivantes:
##' * `treeted` le code du site traité
##' * `traps` le tableau des pièges effectivement utilisés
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
##' @importFrom dplyr %>%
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
    MyTraps <- traps %>%
        sf::st_transform(crs = 'epsg:2975') %>%
        dplyr::mutate(
                   fin = ifelse(is.na(fin), lubridate::today(), fin),
                   fin = as.Date(fin, origin = "1970-01-01")
               )
    stopifnot(length( unique(MyTraps$treatment) ) == 1)
    treated <- unique(MyTraps$treatment)
    coords <- sf::st_coordinates(MyTraps)

    MyData <-
        lapply(
            seq_along(Lx),
            function(x){
                ## Nettoyage et extraction des coordonnées proprement avec sf
                MyTraps$X <- coords[, 1]
                MyTraps$Y <- coords[, 2]

                ## Jointure avec les données de la liste Lx
                q1 <- dplyr::left_join(
                        MyTraps,
                        as.data.frame(Lx[[x]]),
                        by = dplyr::join_by(piege_id)) %>%
            dplyr::filter(dplyr::between(as.Date(period), debut, fin)) %>%
            dplyr::mutate(
                       period = factor(as.character(period))
                   )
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
                       time = floor(as.numeric(
                           as.Date(period) - min(as.Date(period))) / step)
                   )
                return(myd)
            }
        ) %>%
        do.call(rbind, .)

    ## Construction des Meshs (Spatiale et Temporelle)

    ## Limites des prédictions (fmesher utilise sf si précisé)
    bnd <- fmesher::fm_nonconvex_hull(
                        coords,
                        resolution = c(100, 100))

    ## Mesh spatial
    smesh <- fmesher::fm_mesh_2d(
                          boundary = bnd,
                          max.edge = 150,
                          cutoff = 50,
    crs = sf::st_crs("epsg:2975")
    )

    ## Mesh temporel
    tmesh <- fmesher::fm_mesh_1d(
                          loc = 0:max(MyData$time)
                      )

    ## COnfiguration du modèle ST pour inlabru / INLA
    ## Attention, le modèle est TRES sensible à TOUS ces
    ## paramètres (grosse galère avec libpath :-( )
    LIBPATH <- "C:/RLibs/INLA/bin/windows/64bit/external/INLAtools/libINLAtools.so"
    stmodel <- INLAspacetime::stModel.define(
                                  smesh = smesh,
                                  tmesh = tmesh,
                                  model = '121',
                                  control.priors = list(
                                      prs = c(500, 0.1),
                                      prt = c(6, 0.05),
                                      psigma = c(2, 0.05)
                                     ),
                                  constr = TRUE,
                                  libpath = LIBPATH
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
                               family = "nbinomial",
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
            treated = treated,
            traps = MyTraps,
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
##' @importFrom terra ext rast crds interpolate
##' @importFrom fields Tps
##' @importFrom sf st_coordinates
##' @importFrom inlabru predict.bru
predstm <- function(L, res){
    ## 1. Extraction des sommets de la grille spatiale (sf)
    vrt <- fmesher::fm_vertices(L$smesh, format = "sf")

    ## 2. Création du raster cible avec 'terra'
    ext_vrt <- terra::ext(vrt)
    r <- terra::rast(ext_vrt, res = res, crs = "epsg:2975")

    ## 3. Récupération des prédictions du modèle
    pred <- inlabru::predict(L$fit, vrt)

    ## 4. Extraction des coordonnées des sommets pour l'interpolation TPS
    xy_vrt <- sf::st_coordinates(vrt)[, 1:2]

    ## Initialisation des listes pour stocker les rasters par pas de temps
    Lo <- Hi <- M <- list()
    j <- 0

    ## 5. Boucle temporelle
    for(i in 1:L$tmesh$n){
        ## Calcul des indices du vecteur long
        start <- 1 + (i - 1) * L$smesh$n
        end <- start + L$smesh$n - 1

        ## Extraction des statistiques pour le pas de temps i
        val_mean <- pred$Predictor$mean[start:end]
        val_lo   <- pred$Predictor$q0.025[start:end]
        val_hi   <- pred$Predictor$q0.975[start:end]

        ## 6. Interpolation par Splines Plaquées (fields::Tps)
        tpsi  <- fields::Tps(xy_vrt, val_mean, na.rm = T, scale.type = "range", lon.lat = F)
        tpslo <- fields::Tps(xy_vrt, val_lo,   na.rm = T, scale.type = "range", lon.lat = F)
        tpshi <- fields::Tps(xy_vrt, val_hi,   na.rm = T, scale.type = "range", lon.lat = F)

        ## 7. Prédiction spatiale via INTERPOLATE (Correction majeure)
        mi <- try(terra::interpolate(r, tpsi, na.rm = T))
        li <- try(terra::interpolate(r, tpslo, na.rm = T))
        hi <- try(terra::interpolate(r, tpshi, na.rm = T))

        if(!inherits(mi, "try-error") && !inherits(li, "try-error") && !inherits(hi, "try-error")){
            j <- j + 1
            M[[j]]  <- mi
            Lo[[j]] <- li
            Hi[[j]] <- hi
        }
    }

    ## 8. Renvoi des résultats sous forme de SpatRaster multicouches
    myL <- list(
        treated = L$treated,
        traps   =  L$traps,
        mydata  = L$mydata,
        smesh   = L$smesh,
        tmesh   = L$tmesh,
        fit     = L$fit,
        m       = terra::rast(M),
        ll      = terra::rast(Lo),
        ul      = terra::rast(Hi)
    )
    class(myL) <- c("stm", class(myL))
    return(myL)
}

##' @title Méthode générique pour la production de cartes de densité relative.
##' @description Cette fonction produit des cartes de densité relative
##'     couvrant la zone d'étude.
##' @param L liste renvoyée par la fonction `stm`
##' @param ... arguments suppémentaires
##' @export
rdmap <- function(L, ...)
    UseMethod("rdmap", object = L)

##' @title Méthode de production de cartes de densité relative pour
##'     les objets de classe `stm`.
##' @description Cette fonction produit des cartes de densité relative
##'     couvrant la zone d'étude.
##' @param L liste renvoyée par la fonction `stm`
##' @param scalem scalaire numérique dooant la longueur de la barre
##'     d'échelle en mètres
##' @param pos vecteur numérique donnnant la position (x, y) du bord
##'     gauche de la barre d'échelle
##' @details C'est la responsibilité de l'utilisateur de fournir
##' la densité attendue. Dans cette version du package lavsm,
##' deux choix sont possibles : (i) densité attendue ajustée et
##' prédite par un modèle auto-régressif d'ordre 1 et (ii)
##' densité attendue estimée par la moyenne de la densité
##' apparente pour le site étudié. Voir la vignette `Hotspots`.
##' @param ... arguments supplémentaires
##' @importFrom terra rast values mask vect
##' @importFrom rasterVis levelplot
##' @importFrom dplyr left_join distinct select join_by
##' @importFrom sf as_Spatial st_transform st_union
##' @importFrom lattice strip.custom
##' @importFrom latticeExtra layer as.layer
##' @importFrom grDevices colorRampPalette
##' @importFrom RColorBrewer brewer.pal
##' @export
rdmap.stm <- function(L,
                      scalem = 1000,
                      pos = c(.6, .03),
                      ...){
    library(sf)
    m <- exp(L$m)
    lev <- levels(L$mydata$period)

    "time<-" <- function(x, value) {
        terra::time(x) <- value
        return(x)
    }

    names(m) <- paste0("lyr.", 1:terra::nlyr(m))

    data("za", package = "lavsd")
    data("emprise", package = "lavsd")
    data("traps", package = "lavsd")
    treated <- L$treated
    myza <- dplyr::left_join(L$mydata |>
                             dplyr::distinct(piege_id),
                             dplyr::select(traps,
                                           piege_id, zone_alize),
                             by = dplyr::join_by(piege_id)
                             ) |>
        dplyr::distinct(zone_alize)

    myrls <- za[za$num_z %in% myza$zone_alize, ] %>%
        st_geometry() %>%
        st_union() %>%
        st_transform(crs = 'epsg:2975') %>%
        st_sf()

    mycols = grDevices::colorRampPalette(
                            rev(
                                RColorBrewer::brewer.pal(
                                                  n = 9,
                                                  'RdYlGn')))
    my.at <- c(
        -Inf,
        1/5,
        1/2,
        1,
        2,
        5,
        Inf
    )
    my.brks <- seq(
        min(terra::values(m), na.rm = TRUE),
        max(terra::values(m), na.rm = TRUE),
        length.out = length(my.at)
    )
    myck <- list(
        space = "bottom",
        height = .5,
        at = my.brks,
        labels = list(
            at = my.brks,
            labels = sprintf('%4.1f', my.at)
        )
    )
    g <- rasterVis::levelplot(
                   terra::mask(m, myrls),
                   margin = F,
                   col.regions = mycols(length(my.at) - 1),
                   alpha.regions = .7,
                   scales = list(draw = FALSE),
                   colorkey = myck) +
        latticeExtra::as.layer(
                          rasterVis::levelplot(
                                         terra::mask(
                                                    emprise,
                                                    myrls)), under = T)
    update(g,
           strip = lattice::strip.custom(
                                factor.levels = lev))
}

##' @title Méthode `plot` de production de graphique de densité relative pour
##'     les objets de classe `stm`.
##' @description Cette fonction produit un graphe de densité relative
##' marginalisée (par rapport à l'espace) prédite par un modèle de Poisson
##' spatio-temporel de densité relativre couvrant la zone d'étude.
##' @param x Une de classe `stm` renvoyée par la fonction `stm`
##' @param startr la date de début des lâchers de mâles stériles sous la
##' forme d'uner chaîne de caractères au format `yyyy-mm-dd`.
##' @details On utilise les prédictions du modàle spatio-temporel sur les
##' sommets de la grille spatiale utilisée pour estimer le champ aléatoire
##' gaussien pour produire le graphe des densité relative marginalisée.
##' @importFrom stats predict aggregate
##' @importFrom inlabru predict.bru
##'  @importFrom fmesher fm_vertices
##' @importFrom lattice xyplot panel.grid panel.abline lpolygon llines
##' @importFrom grDevices extendrange
##' @export
plot.stm <- function(x, y = NULL, startr = NULL, ...){
  lev <- levels(x$mydata$period)
  stepd <- as.numeric(as.Date(lev[2]) - as.Date(lev[1]))
  vrt <- fmesher::fm_vertices(x$smesh, format = "sf")

  ## 3. Récupération des prédictions du modèle
  pred <- inlabru::predict(x$fit, vrt)

  ## Extraction et restructuration matricielle (N lignes = points d'espace, M colonnes = temps)
  # Chaque colonne représente un pas de temps (i)
  n_spat <- x$smesh$n
  n_temp <- x$tmesh$n

  mat_mu <- matrix(pred$Predictor$mean,     nrow = n_spat, ncol = n_temp)
  mat_lo <- matrix(pred$Predictor$q0.025,   nrow = n_spat, ncol = n_temp)
  mat_hi <- matrix(pred$Predictor$q0.975,   nrow = n_spat, ncol = n_temp)

  ## Calcul direct des moyennes spatiales par pas de temps (colMeans)
  dfr <- data.frame(
    i  = 1:n_temp,
    mu = colMeans(mat_mu, na.rm = TRUE),
    lo = colMeans(mat_lo, na.rm = TRUE),
    hi = colMeans(mat_hi, na.rm = TRUE)
  )

  # Légende (key) harmonisée avec le graphique (Bleu = 4)
  myk <- list(
    space = "top",
    background = grey(.95),
    text = list(
      c("log(densité relative marginale)", "Bande de crédibilité bayésienne à 95%"),
      cex = 0.8
    ),
    lines = list(
      type = "l",
      lwd = c(2, 12),
      col = 4,
      alpha = c(1, 0.25)
    )
  )

  lattice::xyplot(
    mu ~ i,
    data = dfr,
    ylim = grDevices::extendrange(x = c(dfr$lo, dfr$hi)),
    xlab = paste0("Périodes de ", stepd, " jours depuis le début du monitoring"),
    ylab = "log(densité relative)",
    key = myk,
    panel = function(x, y, ...){
      lattice::panel.grid(h = -1, v = -1)

      # Ligne verticale optionnelle (startr)
      if(!is.null(startr)){
        v_pos <- as.numeric(as.Date(startr) - as.Date(lev[1])) / stepd
        lattice::panel.abline(v = v_pos, lty = 4, col = 2)
      }

      # Ligne horizontale à 0
      lattice::panel.abline(h = 0, lty = 4, col = 1)

      # Récupération sécurisée des bornes du panel
      y1 <- dfr$lo[x]
      y2 <- dfr$hi[x]

      # Enveloppe de la bande de crédibilité (Polygone bleu transparent)
      X_poly <- cbind(c(x, rev(x)), c(y1, rev(y2)))
      lattice::lpolygon(X_poly, border = NA, col = 4, alpha = 0.25)

      # Ligne moyenne (Bleu = 4)
      lattice::llines(x, y, lwd = 2, col = 4)
    }
  )
}


##' @title Méthode `plot` de production de graphique de la grille spatiale
##' utiséé dans le modèle spatio-temporel.
##' @description Cette fonction produit un graphique de la grille spatiale
##' utiséé dans le modèle spatio-temporel, ornementée avec les principaux
##' éléments d'intérêt.
##' @param x Une grille spatiale de classe `fm_mesh_2d`.
##' @param traps pièges utilisés pour construire la grille.
##' @param ... arguments reçus ou passés.
##' @importFrom sf st_geometry st_union st_as_sf st_transform
##' @importFrom graphics legend
##' @export
plot_mesh_custom <- function(x, traps, ...) {

  # 1. Vérification si l'objet transmis à 'traps' est valide ou NULL
  if (missing(traps) || is.null(traps)) {
    stop("L'argument 'traps' est manquant ou vaut NULL. Vérifiez le contenu de 'L1'.")
  }

  # 2. Chargement des données géographiques du package
  za <- lavsd::za
  run <- lavsd::run

  # 3. Extraction géométrique
  rls <- za |>
    base::subset(num_z %in% unique(traps$zone_alize)) |>
      sf::st_geometry() |>
      sf::st_transform(crs = 'epsg:2975') |>
    sf::st_union()

  # 4. Dessin du maillage d'origine (via la méthode de fmesher)
  # Comme traps et y sont explicites, '...' ne contient que les options graphiques (ex: main)
  fmesher:::plot.fm_mesh_2d(x, axes = TRUE, ...)
# Superposition des couches géographiques
  plot(sf::st_as_sf(run), col = gray(0.9), border = gray(0.7), add = TRUE)
  # Ré-affichage du maillage au premier plan
  fmesher:::plot.fm_mesh_2d(x, add = TRUE)
  plot(rls, border = "red", lwd = 3, add = TRUE)
  plot(sf::st_geometry(traps), pch = 19, cex = 1.2, col = 3, add = TRUE)

  # 5. Légende et bordure
  legend(
    x = "topleft",
    legend = "pièges",
    col = 3,
    pch = 19,
    box.lty = 0,
    bg = gray(0.95, alpha = 0.8)
  )

  box()
}
