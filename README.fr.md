# Insécurité alimentaire des ménages au Sénégal : FIES (modèle de Rasch) et SCA

**Français** | [English](README.md)

Projet de logiciel statistique (Stata), 2e année Analyste Statisticien, ENSAE Pierre Ndiaye de Dakar, juin 2026.
Auteur : **Ahamed MAMADOU ABDOUL-KARIM**. Encadrement : M. Alioune CISSE.

## Objectif

Mesurer l'insécurité alimentaire des ménages sénégalais avec deux outils qui ne regardent pas la même chose, puis les comparer :

- **FIES** (FAO) : ce que les ménages ont vécu (inquiétude, repas sautés, journée sans manger…) ;
- **SCA** (PAM) : ce que les ménages ont réellement consommé sur 7 jours.

Données : Enquête Harmonisée sur les Conditions de Vie des Ménages (**EHCVM 2021-2022**, ANSD), environ 7 100 ménages, analyses pondérées.

## Méthode

**1. Modèle de Rasch codé à la main.** Pour chaque score brut $s$ (de 1 à 7), le niveau de sévérité $\theta$ est estimé par maximum de vraisemblance, avec un algorithme de **Newton-Raphson écrit directement en Stata** (sans package), à partir des paramètres de sévérité $b_j$ de référence de la FAO.

Probabilité qu'un ménage réponde « oui » à l'item $j$ :

$$P_j(\theta) = \frac{e^{\theta - b_j}}{1 + e^{\theta - b_j}}$$

Log-vraisemblance pour un ménage de score $s$ :

$$\ell(\theta) = \sum_{j=1}^{8} \Big[ x_j \, (\theta - b_j) - \ln\big(1 + e^{\theta - b_j}\big) \Big]$$

Dérivées première et seconde :

$$\ell'(\theta) = s - \sum_{j=1}^{8} P_j(\theta) \qquad\qquad \ell''(\theta) = -\sum_{j=1}^{8} P_j(\theta)\,\big[1 - P_j(\theta)\big]$$

Mise à jour de Newton-Raphson, répétée jusqu'à $\left|\theta^{(k+1)} - \theta^{(k)}\right| < 10^{-4}$ :

$$\theta^{(k+1)} = \theta^{(k)} - \frac{\ell'\big(\theta^{(k)}\big)}{\ell''\big(\theta^{(k)}\big)}$$

| Score brut $s$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| $\hat{\theta}$ estimé | −2,275 | −1,337 | −0,648 | −0,027 | 0,603 | 1,321 | 2,312 |

**2. Score de Consommation Alimentaire.** Pour chaque ménage $i$, $f_g$ est le nombre de jours (de 0 à 7) où le groupe d'aliments $g$ a été consommé :

$$\text{SCA}_i = 2 f_{\text{céréales}} + 3 f_{\text{légumineuses}} + 4 f_{\text{laitiers}} + 4 f_{\text{viandes}} + f_{\text{légumes}} + f_{\text{fruits}} + 0{,}5 f_{\text{sucres}} + 0{,}5 f_{\text{graisses}}$$

Seuils : consommation pauvre si $\text{SCA} < 21$, limite si $21 \le \text{SCA} \le 35$, acceptable si $\text{SCA} > 35$.

**3. Analyse pondérée** (`svy`) selon le sexe, le milieu, le statut matrimonial, l'instruction du chef de ménage et la région, puis croisement FIES × SCA.

## Principaux résultats

- **29,7 %** des ménages en insécurité alimentaire modérée ou grave, très proche du chiffre officiel de l'ANSD (29,9 %).
- Le milieu rural est nettement plus touché (score FIES moyen 3,00 contre 1,99 en ville) ; Tambacounda et Kolda sont les régions les plus exposées.
- Les deux outils ne réagissent pas aux mêmes facteurs : le FIES dépend fortement de l'instruction du chef de ménage, le SCA du sexe.
- 88,9 % des ménages en insécurité grave selon le FIES ont pourtant un SCA « acceptable » : les deux indicateurs sont complémentaires.

## Contenu du dépôt

```
code/fies_rasch_sca.do      programme Stata complet (FIES, Rasch, SCA, analyses pondérées)
rapport/                    rapport final (PDF)
```

## Données

Les fichiers de l'EHCVM ne sont **pas** inclus : ils sont diffusés par l'ANSD et la Banque mondiale sous conditions d'utilisation. On peut les demander sur le catalogue de microdonnées de la Banque mondiale (EHCVM 2021-2022, Sénégal). Il suffit ensuite de modifier la ligne `cd` au début du programme.

## Outils

Stata (`svy`, `recode`, `collapse`, `merge`, boucles `forvalues`).
