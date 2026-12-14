#!/usr/bin/python3
#-*- coding : utf-8 -*-
__authors__ = ("Guillaume GOMEZ", "Quentin RADZIEJEWSKI")
__contact__ = ("guillaume.gomez@umontpellier.fr","quentin.radziejewski@umontpellier.fr")
__version__ = "0.0.1"
__date__ = "08/12/2026"
__licence__ ="""This program is free software: you can redistribute it and/or modify 
        it under the terms of the GNU General Public License as published by
        the Free Software Foundation, either version 3 of the License, or
        (at your option) any later version.
        This program is distributed in the hope that it will be useful,
        but WITHOUT ANY WARRANTY; without even the implied warranty of
        MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
        GNU General Public License for more details.
        You should have received a copy of the GNU General Public License
        along with this program. If not, see <https://www.gnu.org/licenses/>."""

    ### OPTION LIST:
        ##-h or --help : help information
        ##-i or --input: input file (.sam)
        ##-o or --output: output name files (.txt)

    #Synopsis:
        ##SamReader.py -h or --help # launch the help.
        ##SamReader.py -i or --input <file> # Launch SamReader to analyze a samtools file (.sam) and print the result in the terminal
        ##SamReader.py -i or --input <file> -o or --output <name> # Launch SamReader to analyze a samtools file (.sam) and print the result in the file called <name>
  
############### IMPORT MODULES ###############
import os, sys, re
############### FLAG DESCRIPTIONS ###############
flag_descriptions = {   # dico different flag
    "read_paired": "Read appartenant à une paire",
    "read mapped in proper_pair": "Read et partenaire correctement alignés",
    "read_unmapped": "Read non aligné",
    "mate_unmapped": "Partenaire non aligné",
    "read_reverse_strand": "Read aligné sur le brin inverse",
    "mate_reverse_strand": "Partenaire aligné sur le brin inverse",
    "first_in_pair": "Premier read de la paire",
    "second_in_pair": "Second read de la paire",
    "not_primary_alignment": "Alignement secondaire",
    "read_failed_filtering": "Échec du contrôle qualité",
    "PCR_or_duplicate": "Doublon PCR ou optique",
    "supplementary_alignment": "Alignement supplémentaire"
}
############### FUNCTIONS TO :

## 1/ Check, 

### QR_Fonction pour verifier si le fichier existe (rajouter verification si le fichier est un sam)
def checkFileExistence(fichier_sam):
  if not os.path.isfile(fichier_sam):
    sys.exit(f"Erreur : le fichier '{fichier_sam}' est introuvable.") # f=f-string pour afficher le nom du fichier dans le message d'erreur
  elif not fichier_sam.endswith(".sam"): 
    sys.exit(f"Erreur : le fichier '{fichier_sam}' n'est pas un fichier SAM valide.")

def checkSamFileStructure(fichier_sam):
    with open(fichier_sam, "r", encoding="utf-8") as f: # encoding="utf-8" pour eviter les erreurs d'encodage
        for line in f:
            if line.startswith("@"):
                continue  # Ignore les lignes d'en-tête
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 11: # remplacer par len(cols) != 11 ????
                sys.exit(f"Erreur : le fichier '{fichier_sam}' n'a pas une structure SAM valide (moins de 11 colonnes).")

## 2/ Read, 

### QR_Fonction pour creer une copie du fichier sam + nettoyage   ??? utilité pour les autres fonctions ???
def extractionSam(fichierE, fichierS):
    with open(fichierE, "r", encoding="utf-8") as fin, open(fichierS, "w", encoding="utf-8") as fout: # with open pour ouvrir les fichiers en lecture et écriture + fermeture automatique des fichiers après utilisation
        for line in fin:
            if line.startswith("@"):
                continue # saute les lignes commençants par @
            cols = line.rstrip("\n").split("\t")
            fout.write("\t".join(cols[0:9]) + "\n") # \t pour tabulation separateur + \n pour saut de ligne

## 3/ Store,

# Stockage rapport final via une option ? 

## 4/ Analyse 

### QR_Fonction pour compter le nombre de reads par fenetre de taille fixe
def toStringOutput(line):
    fields = line.rstrip("\n").split("\t")
    return f">{fields[0]}\n{fields[9]}\n"

#### Convert the flag into binary ####
def flagBinary(flag) :
    flagB = bin(int(flag))
    flagB = flagB[2:] # Remove '0b' '0b1001101' > '1001101'
    flagB = list(flagB) 
    if len(flagB) < 12: 
        add = 12 - len(flagB)
        for t in range(add):
            flagB.insert(0,'0') #  à la position 0 (debut), ajout '0' 
    return flagB

#### Count the number of reads for each flag ####
def countFlags(sam_line):
    flag_count = {}
    for line in sam_line:
        col_line = line.split("\t")
        flag = int(col_line[1])
        if flag in flag_count:  # Test dictionnaire
            flag_count[flag] += 1
        else:
            flag_count[flag] = 1
    return flag_count # dictionnaire contenant le nombre de lectures pour chaque flag different du fichier

#### Decode the SAM FLAG ####
def decodeFlag(flag):
    flagB = flagBinary(flag)
    properties = {
        "read_paired": int(flagB[-1]),
        "read mapped in proper_pair": int(flagB[-2]),
        "read_unmapped": int(flagB[-3]),
        "mate_unmapped": int(flagB[-4]),
        "read_reverse_strand": int(flagB[-5]),
        "mate_reverse_strand": int(flagB[-6]),
        "first_in_pair": int(flagB[-7]),
        "second_in_pair": int(flagB[-8]),
        "not_primary_alignment": int(flagB[-9]),
        "read_failed_filtering": int(flagB[-10]),
        "PCR_or_duplicate": int(flagB[-11]),
        "supplementary_alignment": int(flagB[-12])
    }
    return properties  # dictionnaire contenant les propriétés du FLAG avec 1 ou 0 selon la présence ou non de la propriété

### QR_Pour selectionner les reads mappés et patial_mapped pour les options B, C et D sous forme de fichier temporaire
def triReads(fichier_sam):
    with open(fichier_sam, "r", encoding="utf-8") as sam_file, open("mapped_reads.sam", "w", encoding="utf-8") as mapped_file:
        for line in sam_file:
            if line.startswith("@") or not line.strip():
                continue
            col_line = line.rstrip("\n").split("\t")
            flag = int(col_line[1])
            if (flag & 0x4) == 0:
                mapped_file.write(line)

#### Count mapped, unmapped and partially mapped reads ####
def analyzeMapping(fichier_sam):
    total_reads = 0
    unmapped_count = 0
    partially_mapped_count = 0
    mapped_count = 0
    flag_count = {}
    cigar_counts = {}
    mapping_stats = {
        "primary_alignments": 0,
        "secondary_alignments": 0,
        "supplementary_alignments": 0,
        "total_mapped": 0,
        "primary_mapped": 0,
        "primary_unmapped": 0,
        "properly_paired": 0,
        "discordant_reads": 0,
        "singletons": 0,
        "inter_chromosomal": 0,
        "inter_chromosomal_mapq5": 0,
        "duplicates": 0,
        "qc_failed": 0
    }

    with open(fichier_sam, "r", encoding="utf-8") as sam_file:
        for line in sam_file:
            if line.startswith("@") or not line.strip():
                continue
            columns = line.rstrip("\n").split("\t")
            flag = int(columns[1])
            total_reads += 1
            flag_count[flag] = flag_count.get(flag, 0) + 1 # initie à 0 si le flag n'existe pas encore dans le dictionnaire, puis ajoute 1 pour chaque occurrence du flag

            is_paired = bool(flag & 0x1)
            is_properly_paired = bool(flag & 0x2)
            read_unmapped = bool(flag & 0x4)
            mate_unmapped = bool(flag & 0x8)
            is_secondary = bool(flag & 0x100)
            is_supplementary = bool(flag & 0x800)
            is_primary = not (is_secondary or is_supplementary)
            read_mapped = not read_unmapped

            if (flag & 0x400):
                mapping_stats["duplicates"] += 1
            if (flag & 0x200):
                mapping_stats["qc_failed"] += 1
            if read_unmapped:
                unmapped_count += 1
            elif is_paired and mate_unmapped:
                partially_mapped_count += 1
            else:
                mapped_count += 1

            if read_mapped:
                mapping_stats["total_mapped"] += 1

            if not is_primary:
                if is_secondary:
                    mapping_stats["secondary_alignments"] += 1
                if is_supplementary:
                    mapping_stats["supplementary_alignments"] += 1
                continue

            mapping_stats["primary_alignments"] += 1
            if read_mapped:
                mapping_stats["primary_mapped"] += 1
                for length, operation in re.findall(r"(\d+)([MIDSHNP=X])", columns[5]): # regex pour extraire longueurs (\d+) et opérations CIGAR ([MIDSHNP=X])
                    length = int(length)
                    cigar_counts[operation] = cigar_counts.get(operation, 0) + length
            else:
                mapping_stats["primary_unmapped"] += 1

            if is_properly_paired:
                mapping_stats["properly_paired"] += 1
            if is_paired and read_mapped and not mate_unmapped and not is_properly_paired:
                mapping_stats["discordant_reads"] += 1
            if is_paired and read_mapped and mate_unmapped:
                mapping_stats["singletons"] += 1

            # Le premier mate représente la paire pour éviter de la compter deux fois.
            if flag & 0x40 and columns[2] != "*" and columns[6] not in ("*", "="): # read 1 aligne, read 2 aligne sur un chromosome different ou sur un chromosome non reference
                mapping_stats["inter_chromosomal"] += 1
                if int(columns[4]) >= 5:
                    mapping_stats["inter_chromosomal_mapq5"] += 1
    return (total_reads, unmapped_count, partially_mapped_count,
            mapped_count, flag_count, mapping_stats, cigar_counts)

##### QR_Partie Position
MOTIF_POS = re.compile(r"^(?!@)\S+\s+\d+\s+(\S+)\s+(\d+)") # recupere le chromosome et la position de la colonne 3 et 4, (?!@) pour ignorer les lignes d'en-tête, S ==> caractère non blanc, s ==> espace, d ==> chiffre, + ==> 1 ou plusieurs fois
def readInterval(fichier_sam, taille_intervalle=100000):
  compteur = {}
  with open(fichier_sam, "r", encoding="utf-8") as f:
    for ligne in f:
      match = MOTIF_POS.match(ligne) # variabble contenant chromosome + position
      if not match:
        continue
      chromosome = match.group(1)
      pos = int(match.group(2))
      if pos == 0 or chromosome == "*":  # Ignore les reads non mappés
        continue
      debut = ((pos - 1) // taille_intervalle) * taille_intervalle + 1 # // pour division entiere
      fin = debut + taille_intervalle - 1
      intervalle = (chromosome, debut, fin)
      compteur[intervalle] = compteur.get(intervalle, 0) + 1
  return dict(sorted(compteur.items())) # retourne un dictionnaire trié par chromosome et intervalle de position

##### QR_Partie Qualite
def qualitesSam(fichier_sam):
  with open(fichier_sam, "r", encoding="utf-8") as f:
    for ligne in f:
      if ligne.startswith("@") or not ligne.strip(): # ignore entete et lignes vides
        continue
      colonnes = ligne.rstrip("\n").split("\t")
      yield int(colonnes[4]) # renvoie une liste des valeurs de la colonne 5 (qualité de mapping) pour chaque read

### Analyse de la repartition des reads selon la qualité
def readQualite(fichier_sam, taille_intervalle=10):
  """Recupere les reads colonne 5."""
  compteur = {}
  for qal in qualitesSam(fichier_sam):
    if qal == 0:
      intervalle = (0, 0)
    else:
      debut = ((qal - 1) // taille_intervalle) * taille_intervalle + 1 #// pour division entiere
      fin = debut + taille_intervalle - 1
      intervalle = (debut, fin)
    compteur[intervalle] = compteur.get(intervalle, 0) + 1
  return dict(sorted(compteur.items())) # renvoie un dictionnaire trié par intervalle de qualité

# mise en forme des resultats 
def hist(compteur, largeur_max=40): # compteur = dictionnaire  intervalles + nb reads 
  if not compteur:
    print("Aucun read mappé trouvé.")
    return
  total = sum(compteur.values()) # total des reads du dictionnaire
  val_max = max(compteur.values()) # valeur maximale dans un intervalle
  val_min = min(compteur.values()) 
  par_chromosome = len(next(iter(compteur))) == 3  # Une clé contient (chromosome, début, fin) si le comptage est fait par chromosome
  w_pos = len(str(max(intervalle[-1] for intervalle in compteur))) # Détermine la largeur nécessaire pour afficher les bornes des intervalles.
  w_nb = len(str(val_max)) # Réserve assez de place pour le plus grand nombre de reads.
  w_chr = max(len(str(intervalle[0])) for intervalle in compteur) if par_chromosome else 0   # Aligne les noms de chromosomes sur celui qui prend le plus de place si abence de chromosome, w_chr = 0
  
  # Prépare l'en-tête ; '^' centre le texte dans la largeur réservée.
  entete = (f"{'Chromosome':^{w_chr}} | " if par_chromosome else "")
  entete += (f"{'Intervalle (pb)':^{w_pos * 2 + 5}} | {'Reads':^{w_nb + 9}} | Distribution")
 
  # Ajuste la ligne de séparation à la largeur de l'en-tête et de l'histogramme.
  separateur = "-" * (len(entete) + largeur_max - 12)
  print(separateur)
  print(entete)
  print(separateur)
  
  for intervalle, nb in compteur.items():
    if par_chromosome:
      chromosome, debut, fin = intervalle
      prefixe = f"{chromosome:>{w_chr}} | " # permet d'aligner les chromosomes à droite dans la largeur réservée, {} insere + :> aligne à droite, {w_chr} largeur réservée pour le chromosome
    else:
      debut, fin = intervalle
      prefixe = ""
    pct = (nb / total) * 100
    longueur_barre = int((nb / val_max) * largeur_max)
    barre = "X" * longueur_barre
    print(f"{prefixe}[{debut:>{w_pos}} - {fin:>{w_pos}}] | {nb:>{w_nb}} ({pct:>5.2f}%) | {barre}")
    #5.2f 5 caractères dont 2 après la virgule pour le pourcentage
  
  print(separateur)
  print(f"Total : {total} reads | Fenetre : {len(compteur)} | "f"Min : {val_min} | Max : {val_max}")
 
#### Summarise the results ####

# Fonction pourcentage
def calculate_percentage(count, denominator):
    return round(count * 100 / denominator, 2) if denominator else 0.0

# Fonction ecriture ligne label + count + pourcentage
def write_count(summary_file, label, count, denominator):
    percentage = calculate_percentage(count, denominator)
    summary_file.write(f"{label}: {count} ({percentage}%)\n")

# Fonction ecriture distribution 
def write_distribution(summary_file, title, entries, denominator):
    summary_file.write(f"\n{title}\n\n")
    for label, count in entries:
        percentage = calculate_percentage(count, denominator)
        summary_file.write(f"{label}: {count} ({percentage}%) reads\n")

# Fonction pour formater les intervalles de position
def format_position_interval(intervalle):
    if len(intervalle) == 3:
        chromosome, debut, fin = intervalle
        return f"{chromosome}: {debut}-{fin}"
    debut, fin = intervalle
    return f"{debut}-{fin}"

# Fonction pour ecrire le rapport de synthese dans un fichier
def Summary(fileName, total_reads, unmapped_count, partially_mapped_count, mapped_count, flag_count, qualite_counts,
            position_counts, mapping_stats=None, cigar_counts=None):
    mapping_stats = mapping_stats or {}

    with open(fileName, "w") as summary_file:
        summary_file.write("~~~~~ MAPPING SUMMARY ~~~~~\n")
        write_count(summary_file, "Total alignments", total_reads, total_reads)
        write_count(summary_file, "Primary alignments", mapping_stats.get("primary_alignments", 0), total_reads)
        write_count(summary_file, "Secondary alignments", mapping_stats.get("secondary_alignments", 0), total_reads)
        write_count(summary_file, "Supplementary alignments", mapping_stats.get("supplementary_alignments", 0), total_reads)
        write_count(summary_file, "Mapped reads (total)", mapping_stats.get("total_mapped", 0), total_reads)
        primary_count = mapping_stats.get("primary_alignments", 0)
        write_count(summary_file, "Mapped reads (primary)", mapping_stats.get("primary_mapped", 0), primary_count)
        write_count(summary_file, "Unmapped reads (primary)", mapping_stats.get("primary_unmapped", 0), primary_count)
        for label, key in (
                ("Properly paired reads", "properly_paired"),
                ("Discordant reads", "discordant_reads"),
                ("Singletons", "singletons"),
                ("Inter-chromosomal pairs", "inter_chromosomal"),
                ("Inter-chromosomal pairs (MAPQ >= 5)", "inter_chromosomal_mapq5")):
            write_count(summary_file, label, mapping_stats.get(key, 0), primary_count)
        for label, key in (("Duplicates", "duplicates"), ("QC-failed reads", "qc_failed")):
            write_count(summary_file, label, mapping_stats.get(key, 0), total_reads)
        
        write_distribution(
            summary_file,
            "~~~~~ READS PER FLAG ~~~~~",
            ((f"FLAG {flag}", count) for flag, count in sorted(flag_count.items())),
            total_reads,
        )
        
        qualite_total = sum(qualite_counts.values())
        write_distribution(
            summary_file,
            "~~~~~ MAPPING QUALITY DISTRIBUTION ~~~~~",
            ((f"{debut}-{fin}", count) for (debut, fin), count in sorted(qualite_counts.items())),
            qualite_total,
        )

        position_total = sum(position_counts.values())
        write_distribution(
            summary_file,
            "~~~~~ POSITION DISTRIBUTION ~~~~~",
            ((format_position_interval(intervalle), count) for intervalle, count in sorted(position_counts.items())),
            position_total,
        )

        summary_file.write("\n~~~~~ CIGAR DISTRIBUTION ~~~~~\n")
        operations = ("M", "I", "D", "S", "H", "N", "P", "=", "X")
        cigar_counts = cigar_counts or {}
        total_cigar_length = sum(cigar_counts.values())
        for operation in operations:
            percentage = calculate_percentage(cigar_counts.get(operation, 0), total_cigar_length)
            summary_file.write(f"{operation}: {percentage}%\n")
            
#### Main function ####
choix_valides = "abcde"

def main(argv):
    manuel = False
    choix_directs = []
    fichier_sam = None
    fichier_sortie = None
    aide = False
    index = 0
    while index < len(argv):
        argument = argv[index]
        if argument in ("-h", "--help"):
            aide = True
            index += 1
        elif argument in ("-m", "--manual"):
            manuel = True
            index += 1
        elif re.fullmatch(r"-m[a-e]+", argument):
            manuel = True
            for lettre in argument[2:].lower():
                if lettre not in choix_valides:
                    sys.exit(f"Erreur : option de menu inconnue '{lettre}' dans '{argument}' (choix possibles : {', '.join(choix_valides)}).")
                if lettre not in choix_directs:   # évite les doublons (-maa)
                    choix_directs.append(lettre)
            index += 1                    
        elif argument in ("-i", "--input", "-o", "--output"):
            if index + 1 >= len(argv):
                sys.exit(f"Erreur : une valeur est requise après '{argument}'.")
            value = argv[index + 1]
            if argument in ("-i", "--input"):
                if fichier_sam is not None:
                    sys.exit("Erreur : plusieurs fichiers d'entrée ont été fournis.")
                fichier_sam = value
            else:
                fichier_sortie = value
            index += 2
        elif argument.startswith("-"):
            sys.exit(f"Erreur : option inconnue '{argument}'.")
        elif fichier_sam is None:
            fichier_sam = argument
            index += 1
        else:
            sys.exit(f"Erreur : argument inattendu '{argument}'.")
    if aide:
        print("Utilisation : SamReader.py [-i/--input] <fichier_entree.sam> "
              "[-o/--output <fichier_rapport.txt>] [-m/--manual | -m<a-e>...] [-h/--help]")
        return
    if fichier_sam is None:
        sys.exit("Utilisation : SamReader.py [-i/--input] <fichier_entree.sam> "
                 "[-o/--output <fichier_rapport.txt>] [-m/--manual | -m<a-e>...] [-h/--help]")

    # Validation du fichier SAM
    checkFileExistence(fichier_sam)
    checkSamFileStructure(fichier_sam)

    fichiers_temporaires = []

    def preparer_mapped_reads(): # fonction pour preparer le fichier mapped_reads.sam si il n'existe pas encore
        if "mapped_reads.sam" not in fichiers_temporaires:
            fichiers_temporaires.append("mapped_reads.sam")
            triReads("fichierTravaille.sam")

    try: # bloc try pour s'assurer que les fichiers temporaires sont supprimés même en cas d'erreur
        fichiers_temporaires.append("fichierTravaille.sam")
        extractionSam(fichier_sam, "fichierTravaille.sam")
        (total_reads, unmapped_count, partially_mapped_count, mapped_count,
         flag_count, mapping_stats, cigar_counts) = analyzeMapping("fichierTravaille.sam")

        def executer_choix(choix):
            if choix == "a":
                print("\n~~~~~ RÉSUMÉ DU MAPPING ~~~~~")

                def affiche_compte(label, count, denominator):
                    percentage = calculate_percentage(count, denominator)
                    print(f"{label}: {count} ({percentage}%)")

                affiche_compte("Alignements totaux", total_reads, total_reads)
                affiche_compte("Reads mappés (total)",
                               mapping_stats["total_mapped"], total_reads)
                affiche_compte("Alignements primaires",
                               mapping_stats["primary_alignments"], total_reads)
                affiche_compte("Alignements secondaires",
                               mapping_stats["secondary_alignments"], total_reads)
                affiche_compte("Alignements supplémentaires",
                               mapping_stats["supplementary_alignments"], total_reads)
                affiche_compte("Reads mappés (primaires)", mapping_stats["primary_mapped"],
                               mapping_stats["primary_alignments"])
                affiche_compte("Reads non mappés (primaires)", mapping_stats["primary_unmapped"],
                               mapping_stats["primary_alignments"])
                for label, key in (
                        ("Reads correctement appariées", "properly_paired"),
                        ("Reads discordants", "discordant_reads"),
                        ("Reads avec mate non mappé", "singletons"),
                        ("Paires interchromosomiques", "inter_chromosomal"),
                        ("Paires interchromosomiques (MAPQ >= 5)", "inter_chromosomal_mapq5"),
                        ):
                    affiche_compte(label, mapping_stats[key],
                                   mapping_stats["primary_alignments"])
                for label, key in (("Doublons", "duplicates"),
                                   ("Reads échoués au contrôle qualité", "qc_failed")):
                    affiche_compte(label, mapping_stats[key], total_reads)

            elif choix == "b":
                preparer_mapped_reads()
                with open("mapped_reads.sam", encoding="utf-8") as f:
                    mapped_flag_count = countFlags(f)
                print("\n~~~~~ DÉCODAGE DES FLAGS ~~~~~")
                for flag, count in sorted(mapped_flag_count.items()):
                    properties = decodeFlag(flag)
                    print("\nDrapeau (FLAG) :", flag)
                    print("Nombre de lectures :", count)
                    print("Représentation binaire :", "".join(flagBinary(flag)))
                    print("Propriétés :")
                    for property_name, value in properties.items():
                        if value == 1:
                            print(" -", flag_descriptions[property_name])

            elif choix == "c":
                preparer_mapped_reads()
                print("\n~~~~~ RÉPARTITION DES READS ~~~~~")
                hist(readInterval("mapped_reads.sam"))

            elif choix == "d":
                preparer_mapped_reads()
                print("\n~~~~~ QUALITÉ DES READS ~~~~~")
                hist(readQualite("mapped_reads.sam"))

            elif choix == "e":
                print("\n~~~~~ RÉPARTITION DU CIGAR ~~~~~")
                operations = ("M", "I", "D", "S", "H", "N", "P", "=", "X")
                total_cigar_length = sum(cigar_counts.values())
                for operation in operations:
                    percentage = calculate_percentage(cigar_counts.get(operation, 0), total_cigar_length)
                    print(f"{operation}: {percentage}%")

        if manuel:
            print("Analyse du fichier SAM :", fichier_sam)
            if choix_directs:
                choix_a_executer = choix_directs      # mode direct : pas de menu
            else:
                saisie = input(
                    "\nMenu :\na) Compter les reads mappées et non mappées"
                    "\nb) Propriétés des drapeaux (FLAG)"
                    "\nc) Répartition des reads"
                    "\nd) Qualité des reads"
                    "\ne) Répartition du CIGAR"
                    "\nVotre choix (a, b, c, d ou e ; plusieurs possibles, ex : bc) : "
                ).strip().lower()
                choix_a_executer = []
                for lettre in saisie:
                    if lettre in choix_valides and lettre not in choix_a_executer:
                        choix_a_executer.append(lettre)
                if not choix_a_executer or any(l not in choix_valides for l in saisie):
                    print("Choix invalide.")
                    choix_a_executer = []

            for choix in choix_a_executer:
                executer_choix(choix)

        if fichier_sortie is not None:
            if "mapped_reads.sam" not in fichiers_temporaires:
                fichiers_temporaires.append("mapped_reads.sam")
                triReads("fichierTravaille.sam")
            qualite_counts = readQualite("mapped_reads.sam")
            position_counts = readInterval("mapped_reads.sam")
            Summary(fichier_sortie, total_reads, unmapped_count,
                    partially_mapped_count, mapped_count, flag_count,
                    qualite_counts, position_counts, mapping_stats, cigar_counts)
            
    finally: # bloc finally pour s'assurer que les fichiers temporaires sont supprimés même en cas d'erreur
        for fichier_temporaire in fichiers_temporaires:
            if os.path.exists(fichier_temporaire):
                os.remove(fichier_temporaire)

############### LAUNCH THE SCRIPT ###############
if __name__ == "__main__":
    main(sys.argv[1:]) # permet de ne pas prendre en compte le nom du script dans les arguments
