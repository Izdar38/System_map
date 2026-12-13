# SamReader.py

`SamReader.py` est un script Python léger qui analyse un fichier d'alignement au format SAM. Il produit des statistiques sur les alignements, les reads mappés, les flags, les qualités, les positions génomiques et les chaînes CIGAR.

## Fonctionnalités

- Compte les alignements totaux, primaires, secondaires et supplémentaires.
- Distingue les reads mappés, non mappés, correctement appariés, discordants et simples.
- Identifie les doublons, les reads ayant échoué au contrôle qualité et les paires interchromosomiques.
- Comptabilise les valeurs de drapeaux SAM (FLAG) et leurs occurrences.
- Affiche la répartition des positions des reads mappés.
- Affiche la répartition des scores de qualité MAPQ.
- Affiche la répartition des opérations CIGAR (`M`, `I`, `D`, `S`, `H`, `N`, `P`, `=`, `X`).
- Peut exporter toutes les statistiques dans un rapport texte.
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
python3 SamReader.py [-i/--input] <fichier_entree.sam> [-o/--output <fichier_rapport.txt>] [-m/--manual] [-h/--help]
```

Le chemin du fichier SAM peut être indiqué directement ou avec `-i`/`--input`.

### Options

| Option | Raccourci | Description |
| :--- | :--- | :--- |
| `--input <fichier.sam>` | `-i <fichier.sam>` | Fichier SAM à analyser. Peut aussi être fourni directement comme premier argument. |
| `--output <fichier.txt>` | `-o <fichier.txt>` | Génère un rapport texte au chemin indiqué. |
| `--manual` | `-m` | Ouvre le menu interactif après l'analyse. |
| `--help` | `-h` | Affiche la syntaxe du script. |

### Exemples

Analyser un fichier SAM :

```bash
python3 SamReader.py mapping.sam
```

Analyser un fichier et générer un rapport :

```bash
python3 SamReader.py -i mapping.sam -o Summary.txt
```

Avec la syntaxe positionnelle :

```bash
python3 SamReader.py mapping.sam -o Summary.txt
```

Ouvrir le menu interactif :

```bash
python3 SamReader.py mapping.sam --manual
```

## Licence

Ce projet est distribué sous licence **GNU General Public License v3.0** (ou ultérieure). Consultez le fichier [LICENSE](LICENSE) pour plus de détails.
