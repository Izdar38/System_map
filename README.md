# SamReader.py

Script en python léger pour analyser rapidement un fichier d'alignement .sam. Fourni une analyse globale des reads présent dans le fichier ainsi que leurs répartition et leurs qualité.

## Fonctionnalités

* Fonctionnalité principale 1 : Retourne le nombre de reads totale, reads mappé, partiellement mappé et non mappé dans dans le fichier .sam.
* Fonctionnalité 2 : Retourne les différents flags et leurs descriptions des différents reads mappé et partiellement mappé.
* Fonctionnalité 3 : Retourne la répartion de la position des reads mappé et partiellement mappé.
* Fonctionnalité 4 : Retourne la répartion de la qualité des reads mappé et partiellement mappé.

## Prérequis

* **Python 3.8** ou supérieur
* Aucune dépendance externe

## Installation

Cloner le dépôt
   ```bash
   mkdir nom-du-depot
   cd nom-du-depot
   git clone https://github.com/Izdar38/System_map.git
   ```

## Utilisation

### Syntaxe générale

```bash
python3 SamReader.py <fichier_entree> [-o/-m]
```

### Arguments et options

| Option | Raccourci | Description | Obligatoire | Défaut |
| :--- | :--- | :--- | :---: | :--- |
| `--manuel` | `-m` | Navigation en mode interaction avec utilisateur | Non | — |
| `--output` | `-o` | Generation fichier resumer | Non | `summary.txt` |
| `--help` | `-h` | Affiche l'aide du script | Non | — |

### Exemple concret

```bash
python3 SamReader.py mapping.sam -m
```

## Licence

Ce projet est un logiciel libre distribué sous licence **GNU General Public License v3.0** (ou ultérieure) — voir le fichier [LICENSE](LICENSE) pour plus de détails.
