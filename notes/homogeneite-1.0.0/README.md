# Obstruction d'équilibre par homogénéité

François McCluskey — note technique 1.0.0, 6 décembre 2026.

**Résultat conditionnel démontré :** des couplages positifs `g_e = (ell_e/ell_0)^(-2) h_e(angles)` donnent, à actions égales fixées, `E(rho) = A/rho`, avec `A > 0`. Un rappel uniquement angulaire ne peut donc produire un équilibre libre fini.

Application du théorème classique d'Euler, **sans revendication de nouveauté mathématique**. Ce résultat ne démontre ni une nouvelle force, ni une stabilité de CHU, ni une propriété physique de canaux hexagonaux réels.

- [Note complète en PDF](NOTE.pdf), [texte source](NOTE.txt).
- [Figure](figure_homogeneite.svg).
- [Contrôle reproductible](verification.py) et [résultats](RESULTATS.json).
- [Archive autonome](homogeneite-1.0.0.zip), [empreinte de l'archive](SHA256SUMS.txt), [manifeste des pièces](MANIFESTE.json).

## Reproduire

Python 3.12 et NumPy 2.3.5 ont été utilisés :

```sh
python -m pip install -r requirements.txt
python verification.py
```

Les résultats numériques peuvent différer à l'arrondi entre environnements. Les assertions du script contrôlent les tolérances annoncées. La preuve analytique n'en dépend pas.

Pour reconstruire le PDF : installer ReportLab, puis `python build_pdf.py`. Le script choisit Segoe UI sur Windows ou DejaVu Sans sur Linux ; un remplacement de police ne change pas les calculs mais peut changer la mise en page et les empreintes du PDF.

## Statut et licences

Texte, figure et données : [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code original : [MIT](LICENSE-MIT.txt). Assistance de Codex et relecture de Claude précisées dans la note ; pas d'évaluation par les pairs ni de simulation matérielle.

Cette note est distincte de la [publication Photon X 1.0.0](https://doi.org/10.5281/zenodo.24873943). Son DOI ne désigne pas la présente note. Les anciens fichiers du dépôt sont préservés.
