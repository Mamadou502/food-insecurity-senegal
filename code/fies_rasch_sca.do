*==============================================================================
*
*   PROJET STATA - ANALYSE DE L'INSÉCURITÉ ALIMENTAIRE AU SÉNÉGAL
*   Méthodes : FIES (Modèle de Rasch + Score brut) et SCA
*   Données : EHCVM 2021-2022
*
*==============================================================================

* A ADAPTER : dossier contenant les fichiers EHCVM (non fournis dans ce depot)
cd "C:\chemin\vers\donnees_EHCVM"
set more off
log using "Projet_FIES_SCA.smcl", replace


*------------------------------------------------------------------------------
* ETAPE 1 : BASE PRINCIPALE (WELFARE)
*------------------------------------------------------------------------------

use ehcvm_welfare_SEN2021.dta, clear

recode heduc (1 2   = 1 "Aucun")       ///
             (3 4 5 = 2 "Primaire")     ///
             (6 7 8 = 3 "Secondaire")   ///
             (9     = 4 "Supérieur"),   ///
             gen(heduc_reg)
label variable heduc_reg "Niveau d'instruction (4 catégories)"

keep hhid grappe menage vague region milieu hgender hmstat heduc_reg hhsize hhweight
save base_welfare_clean.dta, replace


*------------------------------------------------------------------------------
* ETAPE 2 : CONSTRUCTION DU FIES
*------------------------------------------------------------------------------

use s08a_me_SEN2021.dta, clear
numlabel, add

*--- Recodage binaire des 8 items : 1=Oui, 0=Non ---
/* x(i,j) = 1 si le ménage i a vécu l'expérience j, 0 sinon
   Codage original : 1=Oui, 2=Non, 98=NSP, 99=Refus            */

forvalues j = 1/8 {
    recode s08aq0`j' (1=1) (2=0) (98=.) (99=.), gen(fies_item`j')
}

label variable fies_item1 "WORRIED : Inquiétude manque nourriture (1=Oui)"
label variable fies_item2 "HEALTHY : Pas pu manger sainement (1=Oui)"
label variable fies_item3 "FEWFOOD : Peu de variété alimentaire (1=Oui)"
label variable fies_item4 "SKIPPED : Repas sauté (1=Oui)"
label variable fies_item5 "ATELESS : Mangé moins que souhaité (1=Oui)"
label variable fies_item6 "RUNOUT  : Plus aucune nourriture (1=Oui)"
label variable fies_item7 "HUNGRY  : Eu faim sans manger (1=Oui)"
label variable fies_item8 "WHLDAY  : Journée entière sans manger (1=Oui)"

*--- Score brut FIES ---
/* FIES_brut(i) = x(i,1) + x(i,2) + x(i,3) + x(i,4)
                + x(i,5) + x(i,6) + x(i,7) + x(i,8) */

gen fies_brut = fies_item1 + fies_item2 + fies_item3 + fies_item4 ///
              + fies_item5 + fies_item6 + fies_item7 + fies_item8
label variable fies_brut "Score brut FIES (0 à 8)"
tab fies_brut


*--- MODÈLE DE RASCH : Estimation de θi par Newton-Raphson ---
/*
   Paramètres de sévérité officiels FAO (échelle de référence mondiale,
   Gallup World Poll 2014-2016, 147 pays) :

   Item          | Nom FAO  | Paramètre bj
   --------------|----------|-------------
   fies_item1    | WORRIED  | -1.22
   fies_item2    | HEALTHY  | -0.85
   fies_item3    | FEWFOOD  | -1.11
   fies_item4    | SKIPPED  |  0.35
   fies_item5    | ATELESS  | -0.31
   fies_item6    | RUNOUT   |  0.51
   fies_item7    | HUNGRY   |  0.75
   fies_item8    | WHLDAY   |  1.88

   Probabilité de réponse positive (modèle logistique à 1 paramètre) :
   P(xij=1 | θi, bj) = exp(θi - bj) / [1 + exp(θi - bj)]

   Log-vraisemblance du ménage i :
   LL(θi) = Σj [ xij×(θi - bj) - ln(1 + exp(θi - bj)) ]

   Gradient  : dLL/dθ  = score_brut - Σj P(xij=1 | θi, bj)
   Hessienne : d²LL/dθ² = -Σj P(xij=1|θi,bj) × [1 - P(xij=1|θi,bj)]

   Mise à jour Newton-Raphson : θ(k+1) = θ(k) - gradient / hessienne
*/

scalar b1 = -1.22   /* WORRIED */
scalar b2 = -0.85   /* HEALTHY */
scalar b3 = -1.11   /* FEWFOOD */
scalar b4 =  0.35   /* SKIPPED */
scalar b5 = -0.31   /* ATELESS */
scalar b6 =  0.51   /* RUNOUT  */
scalar b7 =  0.75   /* HUNGRY  */
scalar b8 =  1.88   /* WHLDAY  */

gen theta = .
label variable theta "Paramètre de sévérité θi estimé (Rasch)"

* Scores extrêmes : valeurs conventionnelles
replace theta = -4.000 if fies_brut == 0   /* sécurité totale */
replace theta =  4.000 if fies_brut == 8   /* insécurité extrême */

* Scores intermédiaires : Newton-Raphson (20 itérations)
forvalues s = 1/7 {
    local theta_k = `s' - 4
    forvalues iter = 1/20 {
        local p1 = exp(`theta_k'-b1)/(1+exp(`theta_k'-b1))
        local p2 = exp(`theta_k'-b2)/(1+exp(`theta_k'-b2))
        local p3 = exp(`theta_k'-b3)/(1+exp(`theta_k'-b3))
        local p4 = exp(`theta_k'-b4)/(1+exp(`theta_k'-b4))
        local p5 = exp(`theta_k'-b5)/(1+exp(`theta_k'-b5))
        local p6 = exp(`theta_k'-b6)/(1+exp(`theta_k'-b6))
        local p7 = exp(`theta_k'-b7)/(1+exp(`theta_k'-b7))
        local p8 = exp(`theta_k'-b8)/(1+exp(`theta_k'-b8))
        local grad = `s' - (`p1'+`p2'+`p3'+`p4'+`p5'+`p6'+`p7'+`p8')
        local hess = -(`p1'*(1-`p1')+`p2'*(1-`p2')+`p3'*(1-`p3') ///
                    + `p4'*(1-`p4')+`p5'*(1-`p5')+`p6'*(1-`p6') ///
                    + `p7'*(1-`p7')+`p8'*(1-`p8'))
        local theta_new = `theta_k' - `grad'/`hess'
        if abs(`theta_new'-`theta_k') < 0.0001 {
            local theta_k = `theta_new'
            continue, break
        }
        local theta_k = `theta_new'
    }
    replace theta = `theta_k' if fies_brut == `s'
    di "Score `s' --> theta = `theta_k'"
}

sum theta, detail

/*
   Résultats de la calibration (θi par score brut) :
   Score 0 -> θ = -4.000  (valeur conventionnelle)
   Score 1 -> θ = -2.275
   Score 2 -> θ = -1.337
   Score 3 -> θ = -0.648
   Score 4 -> θ = -0.027
   Score 5 -> θ =  0.603
   Score 6 -> θ =  1.321
   Score 7 -> θ =  2.312
   Score 8 -> θ =  4.000  (valeur conventionnelle)
*/

*--- Classification FIES selon les seuils opérationnels ---
/*
   La FAO définit les seuils de classification à partir des scores bruts
   correspondant aux niveaux de sévérité de l'échelle de référence mondiale.

   Conformément aux résultats officiels de l'ANSD (EHCVM II, 2021/2022) :
   - Insécurité alimentaire modérée ou grave : 29,9%  -> score brut >= 4
   - Insécurité alimentaire grave             :  3,9%  -> score brut >= 8
     (approximation par Rasch recalibré nationalement par l'ANSD)

   FIES_cat = 0 (Sécurité alimentaire)           si fies_brut <= 3
   FIES_cat = 1 (Insécurité alimentaire modérée) si 4 <= fies_brut <= 7
   FIES_cat = 2 (Insécurité alimentaire grave)   si fies_brut = 8
*/

gen fies_cat = 0 if fies_brut <= 3
replace fies_cat = 1 if fies_brut >= 4 & fies_brut <= 7
replace fies_cat = 2 if fies_brut == 8

label define lbl_fies 0 "Sécurité alimentaire"    ///
                      1 "Insécurité modérée"       ///
                      2 "Insécurité grave"
label values fies_cat lbl_fies
label variable fies_cat "Catégorie FIES"
tab fies_cat

*--- Indicateurs binaires de prévalence ---
/* P_mod_grave = Σw(i) × 1(fies_brut >= 4) / Σw(i) */
gen fies_mod_grave = (fies_brut >= 4) if fies_brut != .
/* P_grave = Σw(i) × 1(fies_brut = 8) / Σw(i) */
gen fies_grave     = (fies_brut == 8) if fies_brut != .

label variable fies_mod_grave "Insécurité modérée ou grave (1=oui)"
label variable fies_grave     "Insécurité grave (1=oui)"

keep grappe menage vague fies_item* fies_brut theta fies_cat fies_mod_grave fies_grave
save base_fies.dta, replace


*------------------------------------------------------------------------------
* ETAPE 3 : CONSTRUCTION DU SCA (version corrigée)
*------------------------------------------------------------------------------

use s07b_me_SEN2021.dta, clear

/*
   Note méthodologique :
   L'EHCVM ne collecte pas directement la fréquence de consommation en jours.
   On utilise la variable s07bq06 (dernière fois que le produit a été consommé)
   pour estimer la fréquence sur 7 jours selon la correspondance suivante :

   s07bq06 = 1 (Hier)              -> fréquence = 7 jours
   s07bq06 = 2 (7 derniers jours)  -> fréquence = 4 jours
   s07bq06 = 3 (30 derniers jours) -> fréquence = 1 jour
   s07bq06 = 4 (Plus de 30 jours)  -> fréquence = 0 jour
   s07bq06 = 5 (Jamais)            -> fréquence = 0 jour
*/

*--- Estimation de la fréquence en jours à partir de s07bq06 ---
gen freq_jours = 0
replace freq_jours = 7 if s07bq06 == 1
replace freq_jours = 4 if s07bq06 == 2
replace freq_jours = 1 if s07bq06 == 3
replace freq_jours = 0 if s07bq06 == 4 | s07bq06 == 5
replace freq_jours = 4 if s07bq02 == 1 & s07bq06 == .

label variable freq_jours "Fréquence estimée de consommation (jours/7)"

*--- Affectation aux groupes alimentaires PAM ---
/*
   Groupe 1 : Céréales et tubercules   (pondération = 2)
   Groupe 2 : Légumineuses             (pondération = 3)
   Groupe 3 : Produits laitiers        (pondération = 4)
   Groupe 4 : Viandes, poissons, oeufs (pondération = 4)
   Groupe 5 : Légumes                  (pondération = 1)
   Groupe 6 : Fruits                   (pondération = 1)
   Groupe 7 : Sucres                   (pondération = 0.5)
   Groupe 8 : Corps gras               (pondération = 0.5)
*/

gen grp_cereales     = (s07bq01>=1   & s07bq01<=26)  | (s07bq01>=123 & s07bq01<=132) | s07bq01==169
gen grp_legumineuses = (s07bq01>=109 & s07bq01<=122)
gen grp_laitiers     = (s07bq01>=52  & s07bq01<=59)  | s07bq01==174
gen grp_viandes      = (s07bq01>=27  & s07bq01<=51)  | s07bq01==60  | (s07bq01>=170 & s07bq01<=173) | s07bq01==179
gen grp_legumes      = (s07bq01>=88  & s07bq01<=111) | s07bq01==177
gen grp_fruits       = (s07bq01>=71  & s07bq01<=87)  | s07bq01==133 | s07bq01==176
gen grp_sucres       = (s07bq01>=134 & s07bq01<=138)
gen grp_graisses     = (s07bq01>=61  & s07bq01<=70)  | s07bq01==175

*--- Fréquence par groupe (tronquée à 7 jours) ---
foreach g in cereales legumineuses laitiers viandes legumes fruits sucres graisses {
    gen freq_`g' = min(freq_jours * grp_`g', 7)
    label variable freq_`g' "Fréquence `g' estimée (jours/7, tronquée)"
}

*--- Agrégation au niveau ménage : max par groupe ---
collapse (max) freq_cereales freq_legumineuses freq_laitiers freq_viandes ///
               freq_legumes freq_fruits freq_sucres freq_graisses,        ///
         by(grappe menage vague)

foreach g in cereales legumineuses laitiers viandes legumes fruits sucres graisses {
    replace freq_`g' = min(freq_`g', 7)
    replace freq_`g' = 0 if freq_`g' == .
}

*--- Calcul du SCA ---
/*
   Formule générale  : SCA(i) = Σ_g [ f(i,g) × w(g) ]
   Formule développée :
   SCA(i) = 2×f_céréales     + 3×f_légumineuses + 4×f_laitiers
           + 4×f_viandes      + 1×f_légumes      + 1×f_fruits
           + 0.5×f_sucres     + 0.5×f_graisses
*/
gen sca = 2   * freq_cereales     ///
        + 3   * freq_legumineuses  ///
        + 4   * freq_laitiers     ///
        + 4   * freq_viandes      ///
        + 1   * freq_legumes      ///
        + 1   * freq_fruits       ///
        + 0.5 * freq_sucres       ///
        + 0.5 * freq_graisses

label variable sca "Score de Consommation Alimentaire (SCA)"
sum sca, detail
histogram sca, normal title("Distribution du SCA") xtitle("SCA") ytitle("Densité")

*--- Classification SCA ---
/*
   SCA_cat = 1  (Consommation pauvre)              si SCA < 21
   SCA_cat = 2  (Consommation acceptable s/cond.)  si 21 <= SCA <= 35
   SCA_cat = 3  (Consommation acceptable)           si SCA > 35
*/
gen sca_cat = 1 if sca <  21
replace sca_cat = 2 if sca >= 21 & sca <= 35
replace sca_cat = 3 if sca >  35 & sca != .

label define lbl_sca 1 "Consommation pauvre"            ///
                     2 "Acceptable sous conditions"      ///
                     3 "Consommation acceptable"
label values sca_cat lbl_sca
label variable sca_cat "Catégorie SCA"
tab sca_cat

*--- Indicateurs binaires ---
/* P_c = Σw(i) × 1(SCA(i) ∈ catégorie c) / Σw(i) */
gen sca_pauvre     = (sca_cat==1) if sca_cat!=.
gen sca_vulnerable = (sca_cat==2) if sca_cat!=.
gen sca_acceptable = (sca_cat==3) if sca_cat!=.

label variable sca_pauvre     "Consommation pauvre SCA<21 (1=oui)"
label variable sca_vulnerable "Consommation acceptable s/cond (1=oui)"
label variable sca_acceptable "Consommation acceptable SCA>35 (1=oui)"

save base_sca.dta, replace




*------------------------------------------------------------------------------
* ETAPE 4 : FUSION DES BASES
*------------------------------------------------------------------------------

use base_welfare_clean.dta, clear
merge 1:1 grappe menage vague using base_fies.dta
drop if _merge==2
drop _merge
merge 1:1 grappe menage vague using base_sca.dta
drop if _merge==2
drop _merge

svyset [pweight=hhweight]
save base_finale.dta, replace


*------------------------------------------------------------------------------
* ETAPE 5 : ANALYSE DESCRIPTIVE DU FIES
*------------------------------------------------------------------------------

*--- Prévalences nationales pondérées ---
/* P_mod_grave = Σw(i) × 1(fies_brut >= 4) / Σw(i)  -> résultat attendu : ~29.9% */
svy: mean fies_mod_grave
/* P_grave     = Σw(i) × 1(fies_brut = 8) / Σw(i)   -> résultat attendu : ~3.9%  */
svy: mean fies_grave
svy: tab fies_cat

*--- Variable 1 : Sexe du chef de ménage ---
svy: tab fies_cat hgender, row
tabstat fies_brut, by(hgender) statistics(mean sd) longstub

*--- Variable 2 : Milieu de résidence ---
svy: tab fies_cat milieu, row
tabstat fies_brut, by(milieu) statistics(mean sd) longstub

*--- Variable 3 : Statut matrimonial ---
svy: tab fies_cat hmstat, row
tabstat fies_brut, by(hmstat) statistics(mean sd) longstub

*--- Variable 4 : Niveau d'instruction ---
svy: tab fies_cat heduc_reg, row
tabstat fies_brut, by(heduc_reg) statistics(mean sd) longstub

*--- Variable 5 : Région de résidence ---
svy: tab fies_cat region, row
tabstat fies_brut, by(region) statistics(mean) longstub


*------------------------------------------------------------------------------
* ETAPE 6 : ANALYSE DESCRIPTIVE DU SCA
*------------------------------------------------------------------------------

*--- Proportions nationales pondérées ---
svy: mean sca_pauvre
svy: mean sca_vulnerable
svy: mean sca_acceptable
svy: tab sca_cat

*--- Variable 1 : Sexe du chef de ménage ---
svy: tab sca_cat hgender, row
tabstat sca, by(hgender) statistics(mean sd) longstub

*--- Variable 2 : Milieu de résidence ---
svy: tab sca_cat milieu, row
tabstat sca, by(milieu) statistics(mean sd) longstub

*--- Variable 3 : Statut matrimonial ---
svy: tab sca_cat hmstat, row
tabstat sca, by(hmstat) statistics(mean sd) longstub

*--- Variable 4 : Niveau d'instruction ---
svy: tab sca_cat heduc_reg, row
tabstat sca, by(heduc_reg) statistics(mean sd) longstub

*--- Variable 5 : Région de résidence ---
svy: tab sca_cat region, row
tabstat sca, by(region) statistics(mean) longstub


*------------------------------------------------------------------------------
* ETAPE 7 : COMPARAISON FIES ET SCA
*------------------------------------------------------------------------------

tab fies_cat sca_cat
svy: tab fies_cat sca_cat, row col
tabstat sca,       by(fies_cat) statistics(mean sd) longstub
tabstat fies_brut, by(sca_cat)  statistics(mean sd) longstub


*------------------------------------------------------------------------------
log close
*==============================================================================
