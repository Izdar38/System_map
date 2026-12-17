# SamReader

`SamReader.py` est un script Python léger qui analyse un fichier d'alignement au format SAM. Il produit des statistiques sur les alignements, les reads mappés, les flags, les qualités, les positions génomiques et les chaînes CIGAR.

## Fonctionnalités

- Compte les alignements totaux, primaires, secondaires et supplémentaires.
- Distingue les reads mappés, non mappés, correctement appariés, discordants et simples.
- Identifie les doublons, les reads ayant échoué au contrôle qualité et les paires interchromosomiques.
- Comptabilise les valeurs de drapeaux SAM (FLAG) et leurs occurrences.
- Affiche la répartition des positions des reads mappés.
- Affiche la répartition des scores de qualité MAPQ.
- Affiche la répartition des opérations CIGAR (`M`, `I`, `D`, `S`, `H`, `N`, `P`, `=`, `X`) sous forme d'histogrammes, en pourcentage des bases CIGAR et des reads primaires mappés qui portent chaque opération.
- Peut exporter les mêmes affichages que le menu dans un rapport texte. Avec `-o` seul, toutes les analyses sont incluses; avec `-m`, seules les options choisies sont exportées.
- Propose un menu interactif pour consulter les principaux résultats.

## Prérequis

- Python 3.8 ou supérieur.
- Aucune dépendance externe.

## Installation

```bash
git clone https://github.com/Izdar38/System_map.git
cd System_map
```

Le fichier `SamReader.py` se trouve à la racine du dépôt.

## Utilisation

### Syntaxe

```bash
python3 SamReader.py [-i/--input] <fichier_entree.sam> [-o/--output <fichier_rapport.txt>] [--position-interval <pb>] [--mapq-interval <score>] [-m/--manual] [-h/--help]
```

Le chemin du fichier SAM peut être indiqué directement ou avec `-i`/`--input`.

### Options

| Option | Raccourci | Description |
| :--- | :--- | :--- |
| `--input <fichier.sam>` | `-i <fichier.sam>` | Fichier SAM à analyser (peut aussi être fourni directement comme premier argument) |
| `--output <fichier.txt>` | `-o <fichier.txt>` | Génère un rapport texte au chemin indiqué |
| `--position-interval <pb>` | — | Taille des intervalles de position en paires de bases (défaut : `100000`) |
| `--mapq-interval <score>` | — | Taille des intervalles MAPQ (défaut : `10`; MAPQ `0` garde son intervalle dédié) |
| `--manual` | `-m` | Ouvre le menu interactif, qui reste actif jusqu'à ce que `q` soit saisi |
| `--help` | `-h` | Affiche la syntaxe du script |

### Exemples

Analyser un fichier et générer un rapport :

```bash
python3 SamReader.py -i mapping.sam -o Summary.txt
```

Modifier les tailles des histogrammes de position et de qualité :

```bash
python3 SamReader.py -i mapping.sam --position-interval 50000 --mapq-interval 5 -mcd
```

Ouvrir le menu interactif :

```bash
python3 SamReader.py -i mapping.sam --manual
```

## Licence

Ce projet est distribué sous licence **GNU General Public License v3.0** (ou ultérieure). Consultez le fichier [LICENSE](LICENSE) pour plus de détails.
