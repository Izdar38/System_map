#!/usr/bin/python3
#-*- coding : utf-8 -*-


__authors__ = ("XXX", "XXX")
__contact__ = ("XXX@etu.umontpellier.fr","XXX@etu.umontpellier.fr")
__version__ = "0.0.1"
__date__ = "12/14/2021"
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
            if len(cols) < 11:
                sys.exit(f"Erreur : le fichier '{fichier_sam}' n'a pas une structure SAM valide (moins de 11 colonnes).")

def checkSamFileExtension(fichier_sam):
    """Vérifie si le fichier a l'extension .sam."""
    if not fichier_sam.endswith(".sam"):
        sys.exit(f"Erreur : le fichier '{fichier_sam}' n'a pas l'extension .sam.")

## 2/ Read, 

### QR_Fonction pour creer une copie du fichier sam + nettoyage 
def extractionSam(fichierE, fichierS):
    """Copie un fichier SAM en ignorant les lignes commençant par @ et en gardant les colonnes 1 à 9."""
    with open(fichierE, "r", encoding="utf-8") as fin, \
         open(fichierS, "w", encoding="utf-8") as fout:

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

    flagB = bin(int(flag)) # Transform the integer into a binary.
    flagB = flagB[2:] # Remove '0b' Example: '0b1001101' > '1001101'
    flagB = list(flagB) 
    if len(flagB) < 12: # Size adjustement to 12 (maximal flag size)
        add = 12 - len(flagB) # We compute the difference between the maximal flag size (12) and the length of the binary flag.
        for t in range(add):
            flagB.insert(0,'0') # We insert 0 to complete until the maximal flag size.
    return flagB


#### Analyze the unmapped reads (not paired) ####
def unmapped(sam_line):
    
    unmapped_count = 0
    with open ("only_unmapped.fasta", "a+") as unmapped_fasta, open("summary_unmapped.txt", "w") as summary_file:
        for line in sam_line:
            col_line = line.split("\t")
            flag = flagBinary(col_line[1])

            if int(flag[-3]) == 1:
                unmapped_count += 1
                unmapped_fasta.write(toStringOutput(line))

        summary_file.write("Total unmapped reads: " + str(unmapped_count) + "\n") 
        return unmapped_count

### QR_Pour selectionner les reads mappés et patial_mapped pour les options B, C et D sous forme de fichier temporaire

def triReads(fichier_sam):
    with open(fichier_sam, "r", encoding="utf-8") as sam_file, \
         open("mapped_reads.sam", "w", encoding="utf-8") as mapped_file:
        for line in sam_file:
            if line.startswith("@") or not line.strip():
                continue

            col_line = line.rstrip("\n").split("\t")
            flag = int(col_line[1])
            if flag & 0x4 == 0:
                mapped_file.write(line)

#### Analyze the partially mapped reads ####
def partiallyMapped(sam_line):
    
    partially_mapped_count = 0

    with open ("only_partially_mapped.fasta", "a+") as partially_mapped_fasta, open("summary_partially_mapped.txt", "w") as summary_file:
        for line in sam_line:
            col_line = line.split("\t")
            flag = flagBinary(col_line[1]) # We compute the same 

            if int(flag[-2]) == 1: 
                if col_line[5] != "100M": # Ne fait sens que si tous les reads font 100 bases de longueur
                    partially_mapped_count += 1
                    partially_mapped_fasta.write(toStringOutput(line))

        summary_file.write("Total partially mapped reads: " + str(partially_mapped_count) + "\n") 
        return partially_mapped_count

#### Analyze the mapped reads ####
def mapped(fichier_sam):
    with open(fichier_sam, "r", encoding="utf-8") as fichier_sam:
        sam_lines = [
            line for line in fichier_sam
            if line.strip() and not line.startswith("@")
        ]

    total_reads = len(sam_lines)
    unmapped_count = unmapped(sam_lines)
    partially_mapped_count = partiallyMapped(sam_lines)

    mapped_count = total_reads - unmapped_count - partially_mapped_count

    with open("summary_mapped.txt", "w") as summary_file:
        summary_file.write("Total mapped reads: " + str(mapped_count) + "\n")

    return total_reads, unmapped_count, partially_mapped_count,mapped_count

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

#### Count mapped, unmapped and partially mapped reads ####
def analyzeMapping(fichier_sam):

    total_reads = 0    # Initialisation
    unmapped_count = 0
    partially_mapped_count = 0
    mapped_count = 0

    flag_count = {}

    with open(fichier_sam, "r", encoding="utf-8") as fichier_sam:
        for line in fichier_sam:
            if line.startswith("@") or not line.strip():    # Reads only
                continue
            col_line = line.rstrip("\n").split("\t")

            flag = int(col_line[1])

            properties = decodeFlag(flag) # Appel fonction
            total_reads += 1
            flag_count[flag] = flag_count.get(flag, 0) + 1

            if properties["read_unmapped"] == 1:
                unmapped_count += 1

            elif (properties["read_paired"] == 1
                  and properties["mate_unmapped"] == 1):
                partially_mapped_count += 1

            else:
                mapped_count += 1

    return total_reads, unmapped_count, partially_mapped_count, mapped_count, flag_count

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

MOTIF_POS = re.compile(r"^(?!@)\S+\s+\d+\s+\S+\s+(\d+)")
### Analyse de la repartition des reads le long de la sequence
def readInterval(fichier_sam, taille_intervalle=100000):
  """Compte les reads (colonne 4) par fenêtres régulières de taille fixe."""
  if not os.path.isfile(fichier_sam):
    sys.exit(f"Erreur : le fichier '{fichier_sam}' est introuvable.")

  compteur = {}
  with open(fichier_sam, "r", encoding="utf-8") as f:
    for ligne in f:
      match = MOTIF_POS.match(ligne)
      if not match:
        continue

      pos = int(match.group(1))
      if pos == 0:  # Ignore les reads non mappés
        continue

      debut = ((pos - 1) // taille_intervalle) * taille_intervalle + 1
      fin = debut + taille_intervalle - 1
      intervalle = (debut, fin)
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
        pos = int(match.group(1))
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
  # Largeurs dynamiques pour un alignement parfait des colonnes
  w_pos = len(str(max(fin for _, fin in compteur)))
  w_nb = len(str(val_max))
  entete = (
      f"{'Intervalle (pb)':^{w_pos * 2 + 5}} | {'Reads':^{w_nb + 9}} |"
      " Distribution"
  )
  separateur = "-" * (len(entete) + largeur_max - 12)
  print(separateur)
  print(entete)
  print(separateur)
  for (debut, fin), nb in compteur.items():
    pct = (nb / total) * 100
    longueur_barre = int((nb / val_max) * largeur_max)
    barre = "X" * longueur_barre
    print(
        f"[{debut:>{w_pos}} - {fin:>{w_pos}}] | {nb:>{w_nb}} ({pct:>5.2f}%) |"
        f" {barre}"
    )
  print(separateur)
  print(
      f"Total : {total} reads | Fenetre : {len(compteur)} | "
      f"Min : {val_min} | Max : {val_max}"
  )
 
#### Summarise the results ####

def Summary(fileName, total_reads, unmapped_count,
            partially_mapped_count, mapped_count, flag_count, qualite_counts):

    with open(fileName, "w") as summary_file:
        summary_file.write("~~~~~ MAPPING SUMMARY ~~~~~\n")
        summary_file.write("Total reads: " + str(total_reads) + "\n")
        summary_file.write("Unmapped reads: " + str(unmapped_count) + "\n")
        summary_file.write("Partially mapped reads: " + str(partially_mapped_count) + "\n")
        summary_file.write("Mapped reads: " + str(mapped_count) + "\n")
        
        summary_file.write("\n~~~~~ READS PER FLAG ~~~~~\n\n")
        for flag, count in sorted(flag_count.items()): #retourne les compteurs par flag triés
            summary_file.write("FLAG " + str(flag) + ": " + str(count) + " reads\n")
        
        summary_file.write("\n~~~~~ MAPPING QUALITY DISTRIBUTION ~~~~~\n\n")
        for (debut, fin), count in sorted(qualite_counts.items()): #retourne les compteurs quality triés
            summary_file.write(
                str(debut) + "-" + str(fin) + ": " + str(count) + " reads\n"
            )

#### Main function ####

def main(argv):
    manuel = "-m" in argv or "--manual" in argv
    help = "-h" in argv or "--help" in argv
    output = "-o" in argv or "--output" in argv
    if len(argv) < 1 or help :
        print("Usage: SamReader.py <input_file.sam> [-m/--manual] [-h/--help]")
    elif len(argv) >= 1:
        fichier_sam = argv[0]
        extractionSam(fichier_sam,"fichierTravaille.sam")
        checkFileExistence(fichier_sam)
        checkSamFileStructure(fichier_sam)
        checkSamFileExtension(fichier_sam)
        
        if manuel:
          print("Analyzing SAM file:", fichier_sam)
          x=input("\nOptions:\na)Compte les reads mappés et non mappés\nb)Propriétés du mapping (flag)\nc)Repartion des reads\nd)Qualite des reads\nEntrez votre choix (a, b, c ou d): ")
          triReads("fichierTravaille.sam") # Tri des reads mappés et partiellement mappés pour les options B, C et D
          if x == "a":
            total_reads, unmapped_count, partially_mapped_count, mapped_count, flag_count = analyzeMapping("fichierTravaille.sam")
            print("\n~~~~~ MAPPING SUMMARY ~~~~~")
            print("Total reads:", total_reads)
            print("Unmapped reads:", unmapped_count)
            print("Partially mapped reads:", partially_mapped_count)
            print("Mapped reads:", mapped_count)
          elif x == "b":
            flag_count = {}
            with open("mapped_reads.sam", encoding="utf-8") as fichier_sam:
                flag_count = countFlags(fichier_sam)
            print("\n~~~~~ FLAG DECODING ~~~~~")
            for flag, count in sorted(flag_count.items()):
                properties = decodeFlag(flag)
                print("\nFLAG:", flag)
                print("Number of reads:", count)
                print("Binary:", "".join(flagBinary(flag)))
                print("Properties:")
                for property_name, value in properties.items():
                    if value == 1:
                        print(" -", property_name)
          elif x == "c":
            position_counts = readInterval("mapped_reads.sam")
            hist(position_counts)
          elif x == "d":
            qualite_counts = readQualite("mapped_reads.sam")
            hist(qualite_counts)
          else:
            print("Invalid choice.")
        
        if output:
            total_reads, unmapped_count, partially_mapped_count, mapped_count, flag_count = analyzeMapping(fichier_sam)
            triReads(fichier_sam)
            with open("fichierTravaille.sam", encoding="utf-8") as fichier_sam:
                flag_count = countFlags(fichier_sam)
            qualite_counts = readQualite("mapped_reads.sam")
            Summary("summary.txt",total_reads,unmapped_count,partially_mapped_count,mapped_count,flag_count,qualite_counts)

############### LAUNCH THE SCRIPT ###############

if __name__ == "__main__":
    main(sys.argv[1:]) # permet de ne pas prendre en compte le nom du script dans les arguments
    
    
#print(countFlags(open("fichierTravaille.sam","r",encoding="utf-8")))






