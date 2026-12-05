---
title: "Densité relative des oeufs et des femelles"
subtitle: "Efficacité de la TIS renforcée contre le moustique tigre _Aedes albopictus_"
date: "04 décembre 2026"
author:
- name: Renaud Lancelot
  affiliation:
  - UMR Astre, CIRAD, INRAE, Université de Montpellier
  email: renaud.lancelot@cirad.fr
output: 
  bookdown::html_vignette2:
    number_sections: false
    toc: true
    toc_depth: 4
    highlight: kate
    code_folding: hide
    self_contained: true
    embed_fonts: true
package: lavsm
abstract: >
  Cette vignette montre comment estimer la densité relative et le taux
  de suppression des oeufs et des femelles *Aedes albopictusq*
  échantillonnés dans les pièges à oviposition (oeufs) et BGS
  (femelles) du site traité `bsit2` (Langevin Ouest).
  Les jeux de données proviennent de travaux en cours dans le Projet
  [OpTIS](https://optis974.re/) à Saint-Joseph, La Réunion.<br><br>
  **ces données ne sont pas publiques**.
vignette: >
  %\VignetteIndexEntry{Densité relative des oeufs et des femelles}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
csl: the-lancet.csl
bibliography: refs.bib
---


# Préambule

Pour comprendre ce document et savoir le mettre en œuvre en toute
connaissance de cause, il est souhaitable de:

* Connaître les bases de la biologie et de l'écologie des moustiques
  du genre _Aedes_.
  
* Connaître les principales fonctions et quelques opérateurs du [langage
  R](https://cran.r-project.org/doc/manuals/R-intro.html) que nous
  allons utiliser: `c(), list(), matrix(), data.frame(), factor(),
  rbind(), tapply, lapply(), function(), plot(), summary(), <-, ==,
  ifelse(), base::subset(), base::by(), do.call(), dplyr::%>%,
  dplyr:mutate(),...`
  
* Avoir des notions sur le [modèle linéaire](https://cran.r-project.org/doc/manuals/R-intro.html), le [modèle linéaire généralisé](https://cran.r-project.org/doc/manuals/R-intro.html) et le
  [modèle linéaire généralisé à effets mixtes](https://bbolker.github.io/morelia_2018/notes/glmm.html).

# Introduction

## Contexte

La collecte, la gestion et l'analyse des données nécessaires à
l'estimation de la densité relative des populations d'oeufs et de
femelles du moustique *Aedes albopictus* est l'une des activités du
Projet d'Opérationnalisation de la Technique de l'Insecte Stérile
renforcée (OpTIS, financé par La Région de La Réunion et par la
Commission Européenne) comme méthode de suppression. Elle s'intègre
dans la composante du suivi et de l'évaluation de l'efficacité
entomologique de ce projet.

## Objectifs

Savoir estimer la densité relative des oeufs d'*Aedes* exposés à la
TIS renforcée.


# Définitions

1. La **suppression** d'une population de moustiques désigne les
   méthodes - notamment génétiques, visant à réduire, voire à éliminer
   localement ces moustiques[@Wilke2012]. La définition cet indicateur
   s'appuie sur celles des densités de population:
  
  + La **densité apparente** (_m_) est le nombre moyen d'individus
    capturés par piege - et type de piège, et pendant une période
    donnée.

  + La **densité attendue** (_E_) est la densité apparente observée dans
    un site témoin, avec le même type de piège et pendant la même
    période.

  + La densité relative ($\theta$) est le ratio de la densité
    apparente et de la densité attendue: $\theta = m / E$.
 
  + Le **taux de suppression** (_D_) est la densité relative, exprimée en
    proportion de la densité résiduelle par rapport à la densité
    initiale, dans une population de moustiques exposée à un programme
    de lutte pendant une période donnée : $D = 1 - \theta$.




# Définitions

1. La **suppression** d'une population de moustiques désigne les
   méthodes - notamment génétiques, visant à réduire, voire à éliminer
   localement ces moustiques[@Wilke2012]. La définition cet indicateur
   s'appuie sur celles des densités de population:
  
  + La **densité apparente** (_m_) est le nombre moyen d'individus
    capturés par piege - et type de piège, et pendant une période
    donnée.

  + La **densité attendue** (_E_) est la densité apparente observée dans
    un site témoin, avec le même type de piège et pendant la même
    période.

  + La densité relative ($\theta$) est le ratio de la densité
    apparente et de la densité attendue: $\theta = m / E$.
 
  + Le **taux de suppression** (_D_) est la densité relative, exprimée en
    proportion de la densité résiduelle par rapport à la densité
    initiale, dans une population de moustiques exposée à un programme
    de lutte pendant une période donnée : $D = 1 - \theta$.




# Matériel et Méthodes

## Dispositif de terrain

Le monitoring porte sur 75 pièges ovitraps relevés à un pas de temps hebdomadaire
durant 80 semaines consécutives, du
26/05/2025 au 
30/11/2026, 
représentant un total de **4640 observations**.

A chaque relevé hebdomadaire et pour chaque piège, le nombre *m*
d'oeufs observés dans la zone traitée est comparé au nombre d'oeufs
attendus issus du témoin synthétique (noté $E$). Le ratlo $m/E$, i.e.,
la densité relative, est une mesure de la TIS renforcée sur la densité
apparente par rapport à la dynamique du témoin synthétique.


### Oeufs


#### Densités apparentes


```
##     treatment       piege_id           period           m          
##  bsit2   :1600   LG11700:  80   2025-05-26:  58   Min.   :   0.00  
##  control1:1920   LG11800:  80   2025-06-02:  58   1st Qu.:  13.00  
##  control2:1120   LG12600:  80   2025-06-09:  58   Median :  39.00  
##                  LG12700:  80   2025-06-16:  58   Mean   :  59.39  
##                  LG12800:  80   2025-06-23:  58   3rd Qu.:  80.00  
##                  LG12901:  80   2025-06-30:  58   Max.   :1269.00  
##                  (Other):4160   (Other)   :4292
```

#### Densitè relative

Les trois séries (données brutes) ont des profils similaires: pics
d'incidence assez réguliers (approximativement mensuels) avec un
minimum et un maximum communs aux trois séries: juillet et janvier à
mars, respectivement. Cependant, elles sont parfois asynchrones d'une
série à l'autre,

Le début des lâchers de mâles stériles (5 mars 2026) a entraîné de
profonds changements dans la dynamique des densités apparentes des
trois sites (fig. \@ref(fig:mm1)a): l'incidence dans le site traité
est soudainement devenue supérieure à celle observée dans les deux
sites témoins, pendant environ deux mois (mars-avril 2026). Le
phénomène s'est ensuite atténué, avec un fort rebond en
septembre-octobre 2026.


Le besoin d'un témoin synthétique[@Abadie2010] était évident au vu de
l'asynchronicité et des différences d'amplitudes des trois séries
(fig. \@ref(fig:mm1)a). Une approche de moyennage multi-modèles
pondérés par le poids d'Akaike[@Burnham2002] a été adoptée pour
estimer la densité attendue, notamment en raison de sa facilité de
mise en oeuvre et de sa valeur prédictive.

1. On a tout d'abord constitué un pool de pièges, combinant les pièges
   des deux sites témoins.
   
2. Afin de tenir compte de l'asynchronicité des pics de densité
   apparente d'un site à l'autre, on a défini pour chaque piège un
   piège décalé, c'est-à-dire avec la même série de valeurs décalée de
   la première période (7 jours pour les oeufs, 28 jours pour les
   femelles). 
   
3. On a éliminé de cet ensemble de prédicteurs: 
   * les pièges déplacés,
   * les pièges sans variabilté avant le début des lâchers,
   * les pièges avex plus de la moitié de valeurs nulles

4. Les pièges restant ont été triés par corr&lation décroissante
   (corrélation de Spaerman), et les *k* premiers ont constitué la
   liste des prédcteurs retenus pour le processeus de multi-model
   averaging[@Burnham2002]. avec *k* la plus petite de ces trois
   valeurs:
   * taille du pool de prédicteurs (pieges) / 2,
   * nombre de périodes avant le début des lachers * 2
   * nombre de pièges dans le site traité

De plus, on a com

```
##                      SJ00600 offset(log(Ntraps)) SJ00700_L1 SJ00300 VC27000_L1 SJ00600_L1 VC27000
## Sum of weights:      1.00    1.00                0.98       0.97    0.93       0.88       0.87   
## N containing models:  740     740                 654        644     615        623        625   
##                      VC26400 VC25500 SJ00500 VC26100 VC25700 SJ00401 SJ00200 VC25600 SJ00101
## Sum of weights:      0.87    0.87    0.85    0.85    0.81    0.80    0.78    0.77    0.76   
## N containing models:  621     614     617     608     608     608     608     611     608   
##                      VC26900 VC26900_L1 VC26000 VC27400
## Sum of weights:      0.76    0.75       0.75    0.75   
## N containing models:  611     608        610     607
```

```
##     treatment           period           m               trap            E              itime   
##  bsit2   :1580   2025-06-02:  20   Min.   :  0.00   LG11700:  79   Min.   : 13.21   Min.   : 1  
##  control1:   0   2025-06-09:  20   1st Qu.: 13.00   LG11800:  79   1st Qu.: 32.95   1st Qu.:20  
##  control2:   0   2025-06-16:  20   Median : 38.00   LG12600:  79   Median : 47.82   Median :40  
##                  2025-06-23:  20   Mean   : 60.96   LG12700:  79   Mean   : 54.33   Mean   :40  
##                  2025-06-30:  20   3rd Qu.: 79.00   LG12800:  79   3rd Qu.: 68.22   3rd Qu.:60  
##                  2025-07-07:  20   Max.   :740.00   LG12901:  79   Max.   :147.62   Max.   :79  
##                  (Other)   :1460                    (Other):1106
```

<div class="figure">
<img src="figure/so2-1.png" alt="Densités apparente (m) et attendue des oeufs d'*Aedes* avant le début des lâchers de mâles stériles dans le site traité `bsit2`" width="100%" />
<p class="caption">Densités apparente (m) et attendue des oeufs d'*Aedes* avant le début des lâchers de mâles stériles dans le site traité `bsit2`</p>
</div>

# Modèle exploratoire sans *a priori*

* Objectif: identifier des phases de densité relative en relation avec
  la mise en place de la TIS renforcée, et donner des indications sur
  le modèle paramétrique à developper pour tester l'efficacité de la
  TIS renforcée.

* A cette fin nous acons utilisé un modéle additif généralisé (GAM),
  avec une distribution binomiale négative de la réponse, et une
  fonction spline du temps écoulé depuis le début du monitoring,
  avec un noeud toutes les quatre semaines.
  
  NB le parmètre de surdipersion $(\phi)$ de la distribution binomiale
  négative est une "boite noire" rendant compte globalement des
  différentes composantes de la variance "extra-poissonienne": (i)
  surdispersion des donnnées (par rapport à la loi de Poisson), et
  auto-corrélation spatiale (ii) et temporelle (iii) des
  résidus[@Lancelot2017].


<div class="figure">
<img src="figure/mm1-1.png" alt="Evolution de la densité relative des oeufs d'*Aedes* depuis la mise en place du monitoring." width="100%" />
<p class="caption">Evolution de la densité relative des oeufs d'*Aedes* depuis la mise en place du monitoring.</p>
</div>

La fig.~\@ref(fig:mm1), à l'échelle $log(x+1)$, montre (a) l'évolution
de la densité apparente dans les deux sites témoins et dans le site
traité, ainsi que la densité attendue *E* (témoin synthétique) et (b)
l'évolution de la densité relative dans le site traité.

* Avant le début des lâchers, la densité relative fluctue légèrement
  autour de 1, par construction (fig. \@ref(fig:so2).
  
* A pertir du début des lâchers, la densité apparente dans la zone
  traitée connaît des oscilllations de plus marquées avec des pics
  inattendus par rapport au profil saaisonnier antérieur aux lâchers,
  et supérieurs à ceux observés dans les deux zones témoins
  (octobre-novembre 2026). Ces oscillations se retrovent dans la
  densité relative, démulipliées par l'effet ratio. Cette augmentation
  parasoxale de la densité apparente et relative des oeufs d'*Aedes*
  pourrait être expliqué par un phénomène de
  surcompensation[@Evans2022; @Bouyer2023]. En effet, en zone traitée
  `bsit2`, elle correspond à une forte densité d'oeufs (jusqu'à
  740/piège/semaine), sans suppression des oeufs, ni stérilité induite.
  

### Femelles


#### Densités apparentes


```
##     treatment      piege_id           period          m         
##  bsit2   :420   LG11700:  21   2025-05-20: 58   Min.   : 0.000  
##  control1:504   LG11800:  21   2025-06-17: 58   1st Qu.: 0.000  
##  control2:294   LG12600:  21   2025-07-15: 58   Median : 1.000  
##                 LG12700:  21   2025-08-12: 58   Mean   : 1.837  
##                 LG12800:  21   2025-09-09: 58   3rd Qu.: 2.000  
##                 LG12901:  21   2025-10-07: 58   Max.   :42.000  
##                 (Other):1092   (Other)   :870
```

#### Densitè relative


```
##                      offset(log(Ntraps)) SJ00600 VC26000 SJ01100 VC25200 SJ00800_L1 SJ00101 VC27400
## Sum of weights:      1.00                0.98    0.68    0.66    0.52    0.46       0.45    0.42   
## N containing models:   78                  69      42      43      41      37         39      36   
##                      VC26300 SJ01401_L1
## Sum of weights:      0.42    0.41      
## N containing models:   43      40
```

```
##     treatment          period          m               trap           E              itime      
##  bsit2   :400   2025-06-17: 20   Min.   : 0.000   LG11700: 20   Min.   :0.7232   Min.   : 1.00  
##  control1:  0   2025-07-15: 20   1st Qu.: 0.000   LG11800: 20   1st Qu.:1.2773   1st Qu.: 5.75  
##  control2:  0   2025-08-12: 20   Median : 1.000   LG12600: 20   Median :1.7582   Median :10.50  
##                 2025-09-09: 20   Mean   : 1.782   LG12700: 20   Mean   :1.8779   Mean   :10.50  
##                 2025-10-07: 20   3rd Qu.: 2.000   LG12800: 20   3rd Qu.:2.1445   3rd Qu.:15.25  
##                 2025-11-04: 20   Max.   :22.000   LG12901: 20   Max.   :5.2619   Max.   :20.00  
##                 (Other)   :280                    (Other):280
```

<div class="figure">
<img src="figure/ts2-1.png" alt="Densités apparente (m) et attendue femelles *Aedes albopictus* avant le début des lâchers de mâles stériles dans le site traité `bsit2`" width="100%" />
<p class="caption">Densités apparente (m) et attendue femelles *Aedes albopictus* avant le début des lâchers de mâles stériles dans le site traité `bsit2`</p>
</div>


```
## Error:
## ! objet 'sf2' introuvable
```

```
## Error:
## ! objet 'mm2' introuvable
```

#### Taux de suppression


```
## Error:
## ! objet 'mm2' introuvable
```

# Références{-}

<div id="refs"></div>


# Contributeurs{-}

Equipe du projet OpTIS, volet entomologie

* Coordinateur du projet OpTIS : Jérémy Bouyer^1^ 

* Responsable Production d'_Aedes albopictus_ mâles stériles: Cécile
0  Brengues^2^

* Insectarium IRD de Sainte-Clotilde: Waka Mamaï, Anthony Herbin^2^,
  Lise Monti^2^, Mathieu Whiteside^2^, Agnès Violet^1^

* Développement et estimation des indicateurs: Renaud Lancelot^1^, Mario Lopi^1^

* Développement base de données et gitlab LavEval: Vincent Delbar^3^,
  Renaud Lancelot^1^, Jérémy Bouyer^1^, Ronan Brouazin^1^, Alexandre
  L'Hostis^1^

* Echantillonnage et stratégie d'analyse : Renaud Lancelot^1^, Jérémy
  Bouyer^1^, Mario Lopi^1^, Cyril Voss^1^, Cécile Brengues^2^

* Collecte, saisie et gestion des données: Ronan Brouazin^1^,
  Alexandre L'Hostis^1^, Ophélia Devane^1^, Emmanuelle Hascoat^3^,
  Anthony Herbin^3^, Lise Monti^3^, Cyril Voss^1^, Agnès Violet^1^,
  Mathieu Whiteside^3^

* Pilotage du drone de lâcher automatique de mâles stériles: Stéphane
  Pic^4^

^1^ UMR Astre, Cirad - Inrae - Université de Montpellier, plateau
    technique du Cyroi, Sainte-Clotilde, La Réunion

^2^ UMR Mivegec, Ird - Cnrs - Université de Montpellier, plateau
    technique du Cyroi, Sainte-Clotilde, La Réunion

^3^ La TeleScop, Castelnau-le-Lez, France 

^4^Flying  Babouk https://www.flying-babouk.fr/"



# Financement{-}

Ce travail a bénéficié du soutien des projets OpTIS et InterRiskOI,
cofinancé par le FEDER via l'Union européenne et la Région
Réunion. L'Europe s'engage pour La Réunion à travers le FEDER.


