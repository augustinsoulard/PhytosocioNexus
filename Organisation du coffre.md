---
title: Organisation du coffre PhytosocioNexus
type: meta
date_maj: 2026-12-11
---

# Organisation du coffre PhytosocioNexus

Ce coffre (~17 000 fiches) est organisé pour rester **rapide à ouvrir et à rechercher** dans
Obsidian : seuls les fichiers texte (`.md`, `.csv`) restent indexés ; les **fichiers binaires
(PDF, images orphelines) et non-ouvrables (xlsx, R) sont sortis du vault** et rangés dans
`D:\NextCloud\Documents\4_OUTILS\BIBLIOGRAPHIE\phytosocionexus-files/` (voir son
[[readme]] / `readme.md`), accessibles via le partage public
https://nextcloud.synetea.fr/s/Z2mTztZsyt5YRGM.

## Arborescence du vault

```
PhytosocioNexus/
├── index.md ← page d'accueil (classes syntaxonomiques par milieu)
├── Organisation du coffre.md ← ce fichier
├── 1_Methodes/ ← méthodes : bases, analyses, terrain, histoire, enjeux
├── 2_Catalogues-referentiels/ ← fiches des ouvrages de référence (les PDF sont hors coffre)
│ ├── Articles/ ← + fiche regroupée « Articles de phytosociologie »
│ ├── Prodrome/ ← + fiche regroupée « Prodrome des végétations de France (PVF) »
│ ├── Base_ORSAY/ ← base de données ORSAY (CSV conservés ici)
│ ├── Statuts/HIC/ ← + fiche regroupée « Cahiers d'habitats Natura 2000 »
│ ├── Statuts/Listes rouges/ + Statuts/PNA/
│ └── Catalogues référentiels.md ← fiche regroupée des 10 catalogues
├── 3_Flore/ ← fiches taxons (flore, bryophytes, lichens, patrimoniales…)
├── 4_Photos/ ← photos liées aux fiches (img_hic, Photos_flore, …)
├── 5_Syntaxons/ ← fiches syntaxons : <milieu>/<Classe>/<Nom syntaxon>.md
├── 6_Dynamico_catenale/ ← séries de végétation, symphytosociologie
└── 7_typologies/ ← EUNIS_2012/, HIC_EU28/ (+ CSV de trace)
```

## Règle « un PDF = une fiche .md »

- Les **PDF ne vivent plus dans le vault**. Chaque PDF rangé dans
  `phytosocionexus-files/pdf/<cat>/` possède une **fiche de même nom (sans `.pdf`) à son ancien
  emplacement**, avec en frontmatter `type: reference-pdf`, `categorie:`, `lien_pdf:` et un
  lien cliquable vers le PDF.
- Les citations dans les fiches existantes sont des wikilinks vers ces fiches :
  `[[Lafon et al. - 2024 - CatVeg - Catalogue de la végétation de France métropolitaine]]`
  (l'ancien `[[…​.pdf]]` a été remplacé automatiquement le 2026-12-11).
- **Pour ajouter un PDF** : le déposer dans `phytosocionexus-files/pdf/<cat>/`, créer la fiche
  `.md` dans le vault (même nom), avec le lien
  `https://nextcloud.synetea.fr/s/Z2mTztZsyt5YRGM/download?path=/pdf/<cat>&files=<nom URL-encodé>`.
- **Ne pas remettre de xlsx/R dans le vault** : les ranger dans
  `phytosocionexus-files/non-ouvrable-obsidian/` (non indexés).
- Les **images orphelines** (non référencées) sont dans
  `phytosocionexus-files/images-orphelines/` ; les images **liées** restent dans `4_Photos/`.
- Les **CSV restent dans le vault** (traces HIC_EU28, Base ORSAY…) : lisibles et indexables.

## Conventions de nommage des fiches (rappel)

- Jamais de noms d'auteurs dans le nom d'une fiche créée de zéro ; les fichiers existants portant
  des noms d'auteurs sont des synonymes conservés tels quels.
- Compléter une fiche existante en place plutôt que créer un doublon.
- Les sources PDF d'une fiche syntaxon se citent en wikilink vers la fiche du PDF (sans extension).
