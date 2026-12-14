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

flag_descriptions = {   # dico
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
    sys.exit(f"Erreur : le fichier '{fichier_sam}' est introuvable.")
  elif not fichier_sam.endswith(".sam"):
    sys.exit(f"Erreur : le fichier '{fichier_sam}' n'est pas un fichier SAM valide.")

def checkSamFileStructure(fichier_sam):
    """Vérifie si le fichier SAM a une structure valide en vérifiant les lignes d'en-tête et les colonnes."""
    with open(fichier_sam, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("@"):
                continue  # Ignore les lignes d'en-tête
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 11: # remplacer par len(cols) != 11 ????
                sys.exit(f"Erreur : le fichier '{fichier_sam}' n'a pas une structure SAM valide (moins de 11 colonnes).")

## 2/ Read, 

### QR_Fonction pour creer une copie du fichier sam + nettoyage   ??? utilité pour les autres fonctions ???
def extractionSam(fichierE, fichierS):
    """Copie un fichier SAM en ignorant les lignes commençant par @ et en gardant les colonnes 1 à 9."""
    with open(fichierE, "r", encoding="utf-8") as fin, open(fichierS, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith("@"):
                continue # saute les lignes commençants par @
            cols = line.rstrip("\n").split("\t")
            fout.write("\t".join(cols[0:9]) + "\n")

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
            flagB.insert(0,'0') # We insert 0 to complete until the maximal flag size.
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
    return flag_count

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
    return properties    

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
    total_reads = 0    # Initialisation
    unmapped_count = 0
    partially_mapped_count = 0
    mapped_count = 0
    flag_count = {}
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
    cigar_counts = {}

    with open(fichier_sam, "r", encoding="utf-8") as fichier_sam:
        for line in fichier_sam:
            if line.startswith("@") or not line.strip():    # Reads only
                continue
            col_line = line.rstrip("\n").split("\t")
            flag = int(col_line[1])
            properties = decodeFlag(flag) # Appel fonction
            total_reads += 1
            flag_count[flag] = flag_count.get(flag, 0) + 1
            is_primary = ((flag & (0x100 | 0x800)) == 0)
            read_mapped = ((flag & 0x4) == 0)
            mate_mapped = ((flag & 0x8) == 0)
            if (flag & 0x400):
                mapping_stats["duplicates"] += 1
            if (flag & 0x200):
                mapping_stats["qc_failed"] += 1
            if (properties["read_unmapped"] == 1):
                unmapped_count += 1
            elif (properties["read_paired"] == 1 and properties["mate_unmapped"] == 1):
                partially_mapped_count += 1
            else:
                mapped_count += 1
            if read_mapped:
                mapping_stats["total_mapped"] += 1
            if not is_primary:
                if (flag & 0x100):
                    mapping_stats["secondary_alignments"] += 1
                if (flag & 0x800):
                    mapping_stats["supplementary_alignments"] += 1
                continue
            mapping_stats["primary_alignments"] += 1
            if read_mapped:
                mapping_stats["primary_mapped"] += 1
                for length, operation in re.findall(
                        r"(\d+)([MIDSHNP=X])", col_line[5]):
                    length = int(length)
                    cigar_counts[operation] = cigar_counts.get(operation, 0) + length
            else:
                mapping_stats["primary_unmapped"] += 1
            if flag & 0x2:
                mapping_stats["properly_paired"] += 1
            if flag & 0x1 and read_mapped and mate_mapped and not flag & 0x2:
                mapping_stats["discordant_reads"] += 1
            if flag & 0x1 and read_mapped and not mate_mapped:
                mapping_stats["singletons"] += 1
            # Le premier mate représente la paire pour éviter de la compter deux fois.
            if (flag & 0x40 and col_line[2] != "*"
                    and col_line[6] != "*" and col_line[6] != "="):
                mapping_stats["inter_chromosomal"] += 1
                if int(col_line[4]) >= 5:
                    mapping_stats["inter_chromosomal_mapq5"] += 1
    return (total_reads, unmapped_count, partially_mapped_count,
            mapped_count, flag_count, mapping_stats, cigar_counts)

### Analyse the CIGAR = regular expression that summarise each read alignment ###
def readCigar(cigar): 
    ext = re.findall(r'\w',cigar) # split cigar 
    key=[] 
    value=[]    
    val=""
    for i in range(0,len(ext)): # For each numeric values or alpha numeric
        if (ext[i] == 'M' or ext[i] == 'I' or ext[i] == 'D' or ext[i] == 'S' or ext[i] == 'H' or ext[i] == "N" or ext[i] == 'P'or ext[i] == 'X'or ext[i] == '=') :
            key.append(ext[i])
            value.append(val)
            val = ""
        else :
            val = "" + val + ext[i]  # Else concatenate in order of arrival
    dico = {}
    n = 0
    for k in key:   # Dictionnary contruction in range size lists              
        if k not in dico.keys():    # for each key, insert int value
            dico[k] = int(value[n])   # if key not exist, create and add value
            n += 1
        else:
            dico[k] += int(value[n])  # inf key exist add value
            n += 1
    return dico

### Analyse the CIGAR = regular expression that summarise each read alignment ###
def percentMutation(dico): 
    totalValue = 0 # Total number of mutations
    for v in dico :
        totalValue += dico[v]
    mutList = ['M','I','D','S','H','N','P','X','=']
    res = ""
    for mut in mutList : # Calculated percent of mutation if mut present in the dictionnary, else, percent of mut = 0
        if mut in dico.keys() :
            res += (str(round((dico[mut] * 100) / totalValue, 2)) + ";")
        else :
            res += ("0.00" + ";")
    return res

def globalPercentCigar():
    """
      Global representation of cigar distribution.
    """
    with open ("outpuTable_cigar.txt","r") as outpuTable, open("Final_Cigar_table.txt", "w") as FinalCigar:
        nbReads, M, I, D, S, H, N, P, X, Egal = [0 for n in range(10)]
        for line in outpuTable :
            mutValues = line.split(";")
            nbReads += 2
            M += float(mutValues[2])+float(mutValues[12])
            I += float(mutValues[3])+float(mutValues[13])
            D += float(mutValues[4])+float(mutValues[14])
            S += float(mutValues[5])+float(mutValues[15])
            H += float(mutValues[6])+float(mutValues[16])
            N += float(mutValues[7])+float(mutValues[17])
            P += float(mutValues[8])+float(mutValues[18])
            X += float(mutValues[9])+float(mutValues[19])
            Egal += float(mutValues[10])+float(mutValues[20])
        FinalCigar.write("Global cigar mutation observed :"+"\n"
                        +"Alignlent Match : "+str(round(M/nbReads,2))+"\n"
                        +"Insertion : "+str(round(I/nbReads,2))+"\n"
                        +"Deletion : "+str(round(D/nbReads,2))+"\n"
                        +"Skipped region : "+str(round(S/nbReads,2))+"\n"
                        +"Soft Clipping : "+str(round(H/nbReads,2))+"\n"
                        +"Hard Clipping : "+str(round(N/nbReads,2))+"\n"
                        +"Padding : "+str(round(P/nbReads,2))+"\n"
                        +"Sequence Match : "+str(round(Egal/nbReads,2))+"\n"
                        +"Sequence Mismatch : "+str(round(X/nbReads,2))+"\n")

##### QR_Partie Position

MOTIF_POS = re.compile(r"^(?!@)\S+\s+\d+\s+(\S+)\s+(\d+)")
### Analyse de la repartition des reads le long de la sequence
def readInterval(fichier_sam, taille_intervalle=100000):
  """Compte les reads par chromosome et fenêtre régulière de taille fixe."""
  if not os.path.isfile(fichier_sam):
    sys.exit(f"Erreur : le fichier '{fichier_sam}' est introuvable.")
  compteur = {}
  with open(fichier_sam, "r", encoding="utf-8") as f:
    for ligne in f:
      match = MOTIF_POS.match(ligne)
      if not match:
        continue
      chromosome = match.group(1)
      pos = int(match.group(2))
      if pos == 0 or chromosome == "*":  # Ignore les reads non mappés
        continue
      debut = ((pos - 1) // taille_intervalle) * taille_intervalle + 1
      fin = debut + taille_intervalle - 1
      intervalle = (chromosome, debut, fin)
      compteur[intervalle] = compteur.get(intervalle, 0) + 1

  return dict(sorted(compteur.items()))

### Analyse du nb de read dans un intervalle précise
def readPositionSelection(fichier_sam, debut, fin):
  """Compte les reads dont la position (colonne 4) est comprise dans [debut, fin]."""
  if not os.path.isfile(fichier_sam):
    sys.exit(f"Erreur : le fichier '{fichier_sam}' est introuvable.")
  total = 0
  with open(fichier_sam, "r", encoding="utf-8") as f:
    for ligne in f:
      match = MOTIF_POS.match(ligne)
      if match:
        pos = int(match.group(2))
        if pos != 0 and debut <= pos <= fin:
          total += 1
  return total


##### QR_Partie Qualite
def qualitesSam(fichier_sam):
  with open(fichier_sam, "r", encoding="utf-8") as f:
    for ligne in f:
      if ligne.startswith("@") or not ligne.strip():
        continue
      colonnes = ligne.rstrip("\n").split("\t")
      if len(colonnes) < 5:
        continue
      yield int(colonnes[4])

### Analyse de la repartition des reads selon la qualité
def readQualite(fichier_sam, taille_intervalle=10):
  """Recupere les reads colonne 5."""
  compteur = {}
  for qal in qualitesSam(fichier_sam):
    if qal == 0:
      intervalle = (0, 0)
    else:
      debut = ((qal - 1) // taille_intervalle) * taille_intervalle + 1
      fin = debut + taille_intervalle - 1
      intervalle = (debut, fin)
    compteur[intervalle] = compteur.get(intervalle, 0) + 1
  return dict(sorted(compteur.items()))

# mise en forme des resultats 
def hist(compteur, largeur_max=40):
  """Mise en forme sous forme de tableau de la position des reads"""
  if not compteur:
    print("Aucun read mappé trouvé.")
    return
  total = sum(compteur.values())
  val_max = max(compteur.values())
  val_min = min(compteur.values())
  par_chromosome = len(next(iter(compteur))) == 3
  # Largeurs dynamiques pour un alignement parfait des colonnes
  w_pos = len(str(max(intervalle[-1] for intervalle in compteur)))
  w_nb = len(str(val_max))
  w_chr = max(len(str(intervalle[0])) for intervalle in compteur) if par_chromosome else 0
  entete = (f"{'Chromosome':^{w_chr}} | " if par_chromosome else "")
  entete += (
      f"{'Intervalle (pb)':^{w_pos * 2 + 5}} | {'Reads':^{w_nb + 9}} |"
      " Distribution"
  )
  separateur = "-" * (len(entete) + largeur_max - 12)
  print(separateur)
  print(entete)
  print(separateur)
  for intervalle, nb in compteur.items():
    if par_chromosome:
      chromosome, debut, fin = intervalle
      prefixe = f"{chromosome:>{w_chr}} | "
    else:
      debut, fin = intervalle
      prefixe = ""
    pct = (nb / total) * 100
    longueur_barre = int((nb / val_max) * largeur_max)
    barre = "X" * longueur_barre
    print(
        f"{prefixe}[{debut:>{w_pos}} - {fin:>{w_pos}}] | "
        f"{nb:>{w_nb}} ({pct:>5.2f}%) |"
        f" {barre}"
    )
  print(separateur)
  print(
      f"Total : {total} reads | Fenetre : {len(compteur)} | "
      f"Min : {val_min} | Max : {val_max}"
  )
 
#### Summarise the results ####

def Summary(fileName, total_reads, unmapped_count,
            partially_mapped_count, mapped_count, flag_count, qualite_counts,
            position_counts, mapping_stats=None, cigar_counts=None):
    mapping_stats = mapping_stats or {}
    def write_count(summary_file, label, count, denominator):
        percentage = round(count * 100 / denominator, 2) if denominator else 0.0
        summary_file.write(f"{label}: {count} ({percentage}%)\n")

    with open(fileName, "w") as summary_file:
        summary_file.write("~~~~~ MAPPING SUMMARY ~~~~~\n")
        write_count(summary_file, "Total alignments", total_reads, total_reads)
        write_count(summary_file, "Primary alignments",
                    mapping_stats.get("primary_alignments", 0), total_reads)
        write_count(summary_file, "Secondary alignments",
                    mapping_stats.get("secondary_alignments", 0), total_reads)
        write_count(summary_file, "Supplementary alignments",
                    mapping_stats.get("supplementary_alignments", 0), total_reads)
        write_count(summary_file, "Mapped reads (total)",
                    mapping_stats.get("total_mapped", 0), total_reads)
        primary_count = mapping_stats.get("primary_alignments", 0)
        write_count(summary_file, "Mapped reads (primary)",
                    mapping_stats.get("primary_mapped", 0), primary_count)
        write_count(summary_file, "Unmapped reads (primary)",
                    mapping_stats.get("primary_unmapped", 0), primary_count)
        for label, key in (
                ("Properly paired reads", "properly_paired"),
                ("Discordant reads", "discordant_reads"),
                ("Singletons", "singletons"),
                ("Inter-chromosomal pairs", "inter_chromosomal"),
                ("Inter-chromosomal pairs (MAPQ >= 5)", "inter_chromosomal_mapq5")):
            write_count(summary_file, label, mapping_stats.get(key, 0), primary_count)
        for label, key in (("Duplicates", "duplicates"), ("QC-failed reads", "qc_failed")):
            write_count(summary_file, label, mapping_stats.get(key, 0), total_reads)
        
        summary_file.write("\n~~~~~ READS PER FLAG ~~~~~\n\n")
        for flag, count in sorted(flag_count.items()): #retourne les compteurs par flag triés
            percentage = round(count * 100 / total_reads, 2) if total_reads else 0.0
            summary_file.write(f"FLAG {flag}: {count} ({percentage}%) reads\n")
        
        summary_file.write("\n~~~~~ MAPPING QUALITY DISTRIBUTION ~~~~~\n\n")
        qualite_total = sum(qualite_counts.values())
        for (debut, fin), count in sorted(qualite_counts.items()): #retourne les compteurs quality triés
            percentage = round(count * 100 / qualite_total, 2) if qualite_total else 0.0
            summary_file.write(f"{debut}-{fin}: {count} ({percentage}%) reads\n")

        summary_file.write("\n~~~~~ POSITION DISTRIBUTION ~~~~~\n\n")
        position_total = sum(position_counts.values())
        for intervalle, count in sorted(position_counts.items()):
            if len(intervalle) == 3:
                chromosome, debut, fin = intervalle
                label = f"{chromosome}: {debut}-{fin}"
            else:
                debut, fin = intervalle
                label = f"{debut}-{fin}"
            percentage = round(count * 100 / position_total, 2) if position_total else 0.0
            summary_file.write(f"{label}: {count} ({percentage}%) reads\n")

        summary_file.write("\n~~~~~ CIGAR DISTRIBUTION ~~~~~\n")
        operations = ("M", "I", "D", "S", "H", "N", "P", "=", "X")
        cigar_counts = cigar_counts or {}
        total_cigar_length = sum(cigar_counts.values())
        for operation in operations:
            percentage = (round(cigar_counts.get(operation, 0) * 100
                                / total_cigar_length, 2)
                          if total_cigar_length else 0.0)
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
        elif re.fullmatch(r"-m[A-Za-z]+", argument):
            manuel = True
            for lettre in argument[2:].lower():
                if lettre not in choix_valides:
                    sys.exit(f"Erreur : option de menu inconnue '{lettre}' dans "
                             f"'{argument}' (choix possibles : "
                             f"{', '.join(choix_valides)}).")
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

    checkFileExistence(fichier_sam)
    checkSamFileStructure(fichier_sam)

    fichiers_temporaires = []

    def preparer_mapped_reads():
        if "mapped_reads.sam" not in fichiers_temporaires:
            fichiers_temporaires.append("mapped_reads.sam")
            triReads("fichierTravaille.sam")

    try:
        fichiers_temporaires.append("fichierTravaille.sam")
        extractionSam(fichier_sam, "fichierTravaille.sam")
        (total_reads, unmapped_count, partially_mapped_count, mapped_count,
         flag_count, mapping_stats, cigar_counts) = analyzeMapping("fichierTravaille.sam")

        def executer_choix(choix):
            if choix == "a":
                print("\n~~~~~ RÉSUMÉ DU MAPPING ~~~~~")

                def affiche_compte(label, count, denominator):
                    percentage = round(count * 100 / denominator, 2) if denominator else 0.0
                    print(f"{label}: {count} ({percentage}%)")

                affiche_compte("Alignements totaux", total_reads, total_reads)
                affiche_compte("Reads mappées (total)",
                               mapping_stats["total_mapped"], total_reads)
                affiche_compte("Alignements primaires",
                               mapping_stats["primary_alignments"], total_reads)
                affiche_compte("Alignements secondaires",
                               mapping_stats["secondary_alignments"], total_reads)
                affiche_compte("Alignements supplémentaires",
                               mapping_stats["supplementary_alignments"], total_reads)
                affiche_compte("Reads mappées (primaires)", mapping_stats["primary_mapped"],
                               mapping_stats["primary_alignments"])
                affiche_compte("Reads non mappées (primaires)", mapping_stats["primary_unmapped"],
                               mapping_stats["primary_alignments"])
                for label, key in (
                        ("Reads correctement appariées", "properly_paired"),
                        ("Reads discordantes", "discordant_reads"),
                        ("Reads avec mate non mappé", "singletons"),
                        ("Paires interchromosomiques", "inter_chromosomal"),
                        ("Paires interchromosomiques (MAPQ >= 5)", "inter_chromosomal_mapq5"),
                        ):
                    affiche_compte(label, mapping_stats[key],
                                   mapping_stats["primary_alignments"])
                for label, key in (("Doublons", "duplicates"),
                                   ("Reads échouées au contrôle qualité", "qc_failed")):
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
                    percentage = (round(cigar_counts.get(operation, 0) * 100
                                        / total_cigar_length, 2)
                                  if total_cigar_length else 0.0)
                    print(f"{operation}: {percentage}%")

        if manuel:
            print("Analyse du fichier SAM :", fichier_sam)
            choix = input(
                "\nMenu :\na) Compter les reads mappées et non mappées"
                "\nb) Propriétés des drapeaux (FLAG)"
                "\nc) Répartition des reads"
                "\nd) Qualité des reads"
                "\ne) Répartition du CIGAR"
                "\nVotre choix (a, b, c, d ou e) : "
            )
            if choix == "a":
                print("\n~~~~~ RÉSUMÉ DU MAPPING ~~~~~")
                def affiche_compte(label, count, denominator):
                    percentage = round(count * 100 / denominator, 2) if denominator else 0.0
                    print(f"{label}: {count} ({percentage}%)")
                affiche_compte("Alignements totaux", total_reads, total_reads)
                affiche_compte("Reads mappées (total)",
                               mapping_stats["total_mapped"], total_reads)
                affiche_compte("Alignements primaires",
                               mapping_stats["primary_alignments"], total_reads)
                affiche_compte("Alignements secondaires",
                               mapping_stats["secondary_alignments"], total_reads)
                affiche_compte("Alignements supplémentaires",
                               mapping_stats["supplementary_alignments"], total_reads)
                affiche_compte("Reads mappées (primaires)", mapping_stats["primary_mapped"],
                               mapping_stats["primary_alignments"])
                affiche_compte("Reads non mappées (primaires)", mapping_stats["primary_unmapped"],
                               mapping_stats["primary_alignments"])
                for label, key in (
                        ("Reads correctement appariées", "properly_paired"),
                        ("Reads discordantes", "discordant_reads"),
                        ("Reads avec mate non mappé", "singletons"),
                        ("Paires interchromosomiques", "inter_chromosomal"),
                        ("Paires interchromosomiques (MAPQ >= 5)", "inter_chromosomal_mapq5"),
                        ):
                    affiche_compte(label, mapping_stats[key],
                                   mapping_stats["primary_alignments"])
                for label, key in (("Doublons", "duplicates"),
                                   ("Reads échouées au contrôle qualité", "qc_failed")):
                    affiche_compte(label, mapping_stats[key], total_reads)
            elif choix in ("b", "c", "d"):
                fichiers_temporaires.append("mapped_reads.sam")
                triReads("fichierTravaille.sam")
                if choix == "b":
                    with open("mapped_reads.sam", encoding="utf-8") as fichier_sam:
                        mapped_flag_count = countFlags(fichier_sam)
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
                    hist(readInterval("mapped_reads.sam"))
                else:
                    hist(readQualite("mapped_reads.sam"))
            elif choix == "e":
                print("\n~~~~~ RÉPARTITION DU CIGAR ~~~~~")
                operations = ("M", "I", "D", "S", "H", "N", "P", "=", "X")
                total_cigar_length = sum(cigar_counts.values())
                for operation in operations:
                    percentage = (round(cigar_counts.get(operation, 0) * 100
                                        / total_cigar_length, 2)
                                  if total_cigar_length else 0.0)
                    print(f"{operation}: {percentage}%")
            else:
                print("Choix invalide.")

        if fichier_sortie is not None:
            if "mapped_reads.sam" not in fichiers_temporaires:
                fichiers_temporaires.append("mapped_reads.sam")
                triReads("fichierTravaille.sam")
            qualite_counts = readQualite("mapped_reads.sam")
            position_counts = readInterval("mapped_reads.sam")
            Summary(fichier_sortie, total_reads, unmapped_count,
                    partially_mapped_count, mapped_count, flag_count,
                    qualite_counts, position_counts, mapping_stats, cigar_counts)
    finally:
        for fichier_temporaire in fichiers_temporaires:
            if os.path.exists(fichier_temporaire):
                os.remove(fichier_temporaire)

############### LAUNCH THE SCRIPT ###############

if __name__ == "__main__":
    main(sys.argv[1:]) # permet de ne pas prendre en compte le nom du script dans les arguments
