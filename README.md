# Régression linéaire multiple

**Simuler et analyser une régression linéaire multiple.**

Cette application Shiny, entièrement en français, fait partie de [DCStats](https://dcstats.org), un ensemble gratuit d'applications et de manuels pour apprendre les statistiques.

- [Utiliser l'application en ligne](https://shiny.dcstats.org/MultReg/)
- [Consulter le manuel pédagogique](https://dcstats.org/MultReg/)

## Dans l'application

- Introduction
- Données
- Affichage des Données
- Statistiques Descriptives
- Résumé
- Relations
- Structure
- Analyse
- Modèle Complet
- Régression hiérarchique
- Évolution des coefficients
- Diagnostics
- Colinéarité
- Postulats

## Exécuter l'application localement

Installez R, puis les paquets nécessaires :

```r
install.packages(c("shiny", "bslib", "dplyr", "ggplot2", "GGally", "DT", "lmtest", "rhandsontable", "car", "moments", "gt", "olsrr", "relaimpo", "haven"))
```

Depuis le dossier du dépôt :

```r
shiny::runApp()
```

## Licence

Code de l'application : GPL-3.0. Voir le fichier `LICENSE`.

Manuel (dossier `manuel/`) : [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/deed.fr). Vous pouvez le copier, l'adapter et le distribuer à des fins non commerciales, en citant l'auteur et en partageant vos adaptations sous la même licence.

## Auteur

Daniel Coulombe, Ph.D. — <https://dcstats.org>
