#!/usr/bin/python3
#-*- coding : utf-8 -*-
__authors__ = ("Guillaume GOMEZ", "Quentin RADZIEJEWSKI")
__contact__ = ("guillaume.gomez@umontpellier.fr","quentin.radziejewski@umontpellier.fr")
__version__ = "1.0.0"
__date__ = "17/12/2026"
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

HELP_TEXT = """\
SamReader.py - analyze a SAM alignment file

USAGE
  python3 SamReader.py [-i/--input] <input_file.sam> [options]
  python3 SamReader.py <input_file.sam> [options]

OPTIONS
  -h, --help
      Display this help message.
  -i, --input <file.sam>
      Input SAM file. The file can also be given as the first argument.
  -o, --output <file.txt>
      Write the report to a text file. Without --manual, all analyses are
      included; with --manual, the selected analyses are written.
  --position-interval <bp>
      Set the position histogram window in base pairs (default: 100000).
      Must be a positive integer.
  --mapq-interval <score>
      Set the MAPQ histogram window (default: 10). MAPQ 0 keeps its own bin.
      Must be a positive integer.
  -m, --manual
      Open the interactive menu. Choose one or more options (a-e); enter q
      to quit.
  -m<options>
      Run menu options directly without prompting, e.g. -mce.

MENU OPTIONS
  a  Mapping summary
  b  FLAG properties
  c  Read position distribution
  d  MAPQ distribution
  e  CIGAR distribution by bases and reads

EXAMPLES
  python3 SamReader.py -i reads.sam
  python3 SamReader.py reads.sam -o report.txt
  python3 SamReader.py -i reads.sam --position-interval 50000 --mapq-interval 5 -mcd
"""
  
############### IMPORT MODULES ###############
import os, sys, re

############### FLAG/CIGAR DESCRIPTIONS ###############

CIGAR_OPERATIONS = ("M", "I", "D", "S", "H", "N", "P", "=", "X")

flag_descriptions = {   # dictionary for different flags
    "read_paired": "Read paired: read came from template with multiple segments (typically paired)",
    "read mapped in proper_pair": "Read mapped in proper pair: both reads in a paired-end template aligned to the reference with the expected orientation and insert size",
    "read_unmapped": "Read unmapped: the sequencing read did not align to the reference genome",
    "mate_unmapped": "Mate unmapped: the other read (mate) in the paired-end template did not map to the reference genome",
    "read_reverse_strand": "Read reverse strand: the aligned read sequence was reverse-complemented to match the reverse (-) strand of the reference genome",
    "mate_reverse_strand": "Mate reverse strand: the other read in the pair (mate) aligned to the reverse strand of the reference genome",
    "first_in_pair": "First in pair: this alignment is the first segment of a paired-end sequencing fragment",
    "second_in_pair": "Second in pair: this alignment is the second segment of a paired-end sequencing fragment",
    "not_primary_alignment": "Not primary aligment: this aligment is secondary (extra hit) for a sequencing read that mapped to more than one place",
    "read_failed_filtering": "Read failed filtering: the read failed platform or vendor quality checks",
    "PCR_or_duplicate": "PCR or duplicate: the alignment is flagged as a duplicate of another read",
    "supplementary_alignment": "Supplementary aligment: this alignment is an additional linear piece of a chimeric (split) alignment"
}

############### FUNCTIONS TO :

##### 1/ Check  #####

### QR_Fonction to check file existence
def checkFileExistence(sam_file):
  if not os.path.isfile(sam_file):
    sys.exit(f"Erreur : File '{sam_file}' cannot be found.") # f=f-string to display the filename in the error message
  elif not sam_file.endswith(".sam"): 
    sys.exit(f"Erreur : File '{fichier_sam}' is not a valid SAM file.")

##### 2/ Read #####

#### Convert the flag into binary list ####
def flagBinary(flag):
    flagB = list(bin(int(flag))[2:])       # '0b1010011' -> ['1','0','1','0','0','1','1']
    if len(flagB) < 12:                    # fill to the left with 0s until length = 12
        add = 12 - len(flagB)
        for t in range(add):
            flagB.insert(0,'0') #  at position 0 (start), insert '0' 
    return flagB

#### Decode the SAM FLAG ####
def decodeFlag(flag):
    flagB = flagBinary(flag)
    properties = {
        "read_paired": int(flagB[-1]),                  # 0x1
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
        "supplementary_alignment": int(flagB[-12])      # 0x800
    }
    return properties  # dictionary containing FLAG properties with 0 or 1 according to the presence of the property

##### 3/ Analyse #####

def analyzeMapping(sam_file, interval_size=100000, mapq_size=10): # only one read
    total_reads = 0                 
    flag_count = {}                 
    flag_count_mapped = {}          # option b
    cigar_base_counts = {}          # option e (base)
    cigar_read_counts = {}          # option e (read)
    position_counts = {}            # option c
    quality_counts = {}             # option d
    mapping_stats = {
        "primary_reads": 0,
        "secondary_reads": 0,
        "supplementary_reads": 0,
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

    with open(sam_file, "r", encoding="utf-8") as f:
        for num_line, line in enumerate(f, 1):       # num_line for error messages
            if line.startswith("@") or not line.strip():
                continue
            col_line = line.rstrip("\n").split("\t")

            # Validating structure
            if len(col_line) < 11:
                sys.exit(f"Error : line {num_line} in '{sam_file}' invalid "
                         f"(less than 11 columns).")

            flag = int(col_line[1])
            total_reads += 1
            flag_count[flag] = flag_count.get(flag, 0) + 1
            is_primary = ((flag & (0x100 | 0x800)) == 0)
            read_mapped = ((flag & 0x4) == 0)
            mate_mapped = ((flag & 0x8) == 0)

            if flag & 0x400:
                mapping_stats["duplicates"] += 1
            if flag & 0x200:
                mapping_stats["qc_failed"] += 1

            if read_mapped:
                mapping_stats["total_mapped"] += 1
                flag_count_mapped[flag] = flag_count_mapped.get(flag, 0) + 1

                # Distribution MAPQ
                mapq = int(col_line[4])
                if mapq == 0:
                    key_quality = (0, 0)
                else:
                    start_q = ((mapq - 1) // mapq_size) * mapq_size + 1
                    key_quality = (start_q, start_q + mapq_size - 1)
                quality_counts[key_quality] = quality_counts.get(key_quality, 0) + 1

                # Distribution of positions per interval
                chromosome = col_line[2]
                pos = int(col_line[3])
                if pos != 0 and chromosome != "*":
                    start_p = ((pos - 1) // interval_size) * interval_size + 1
                    key_position = (chromosome, start_p, start_p + interval_size - 1)
                    position_counts[key_position] = position_counts.get(key_position, 0) + 1

            # secondary/supplementary reads
            if not is_primary:
                if flag & 0x100:
                    mapping_stats["secondary_reads"] += 1
                if flag & 0x800:
                    mapping_stats["supplementary_reads"] += 1
                continue

            # primary reads only
            mapping_stats["primary_reads"] += 1
            if read_mapped:
                mapping_stats["primary_mapped"] += 1
                read_operations = set()
                for length, operation in re.findall(r"(\d+)([MIDSHNP=X])", col_line[5]):
                    cigar_base_counts[operation] = cigar_base_counts.get(operation, 0) + int(length)
                    read_operations.add(operation)
                for operation in read_operations:
                    cigar_read_counts[operation] = (
                        cigar_read_counts.get(operation, 0) + 1
                    )
            else:
                mapping_stats["primary_unmapped"] += 1

            if flag & 0x2:
                mapping_stats["properly_paired"] += 1
            if flag & 0x1 and read_mapped and mate_mapped and not flag & 0x2:
                mapping_stats["discordant_reads"] += 1
            if flag & 0x1 and read_mapped and not mate_mapped:
                mapping_stats["singletons"] += 1
            # First mate count for the pair
            if (flag & 0x40 and col_line[2] != "*"
                    and col_line[6] != "*" and col_line[6] != "="):
                mapping_stats["inter_chromosomal"] += 1
                if int(col_line[4]) >= 5:
                    mapping_stats["inter_chromosomal_mapq5"] += 1

    return {
        "total_reads": total_reads,
        "flag_count": flag_count,
        "flag_count_mapped": flag_count_mapped,
        "mapping_stats": mapping_stats,
        "cigar_base_counts": cigar_base_counts,
        "cigar_read_counts": cigar_read_counts,
        "position_counts": dict(sorted(position_counts.items())),
        "quality_counts": dict(sorted(quality_counts.items())),
    }
        
##### 4/ Display #####

# Display table + histogramme from dictionary
def hist(counter, max_width=40, sortie=None, denominator=None,
         category_label=None, value_label="Reads"):
    """Display a histogram for interval-based or categorical counts."""
    if sortie is None:
        sortie = sys.stdout
    if not counter:
        message = "No data to display." if category_label else "No mapped read found."
        print(message, file=sortie)
        return

    total = sum(counter.values())
    denominator = total if denominator is None else denominator
    if denominator == 0:
        message = "No data to display." if category_label else "No mapped read found."
        print(message, file=sortie)
        return

    max_value = max(counter.values())
    min_value = min(counter.values())

    if category_label:
        width_label = max(
            len(category_label),
            max(len(str(category)) for category in counter),
        )
        width_count = len(str(max_value))
        header = (
            f"{category_label:^{width_label}} | "
            f"{value_label:^{width_count + 9}} | Distribution"
        )
        separator = "-" * (len(header) + max_width - 12)
        print(separator, file=sortie)
        print(header, file=sortie)
        print(separator, file=sortie)
        for category, count in counter.items():
            percentage = calculate_percentage(count, denominator)
            bar_length = int(count / max_value * max_width) if max_value else 0
            bar = "X" * bar_length
            print(
                f"{str(category):>{width_label}} | "
                f"{count:>{width_count}} ({percentage:>5.2f}%) | {bar}",
                file=sortie,
            )
        print(separator, file=sortie)
        print(
            f"Total : {denominator} {value_label.lower()} | "
            f"Occurrences : {total} | Categories : {len(counter)} | "
            f"Min : {min_value} | Max : {max_value}",
            file=sortie,
        )
        return

    par_chromosome = len(next(iter(counter))) == 3  # key(chr, start, end)
    # Dynamic dimensions
    w_pos = len(str(max(interval[-1] for interval in counter)))
    w_nb = len(str(max_value))
    w_chr = max(len(str(interval[0])) for interval in counter) if par_chromosome else 0
    header = (f"{'Chromosome':^{w_chr}} | " if par_chromosome else "")
    header += (
        f"{'Interval (pb)':^{w_pos * 2 + 5}} | {'Reads':^{w_nb + 9}} |"
        " Distribution"
    )
    separator = "-" * (len(header) + max_width - 12) # adapted to width
    print(separator, file=sortie)
    print(header, file=sortie)
    print(separator, file=sortie)
    for interval, nb in counter.items():
        if par_chromosome:
            chromosome, start, end = interval
            prefix = f"{chromosome:>{w_chr}} | "
        else:
            start, end = interval
            prefix = ""
        pct = (nb / denominator) * 100
        bar_length = int((nb / max_value) * max_width) if max_value else 0
        bar = "X" * bar_length
        print(
            f"{prefix}[{start:>{w_pos}} - {end:>{w_pos}}] | "
            f"{nb:>{w_nb}} ({pct:>5.2f}%) |"
            f" {bar}",
            file=sortie,
        )
    print(separator, file=sortie)
    print(
        f"Total : {total} reads | Intervals : {len(counter)} | "
        f"Min : {min_value} | Max : {max_value}",
        file=sortie,
    )

#### Summarise the results ####

def calculate_percentage(count, denominator):
    return round(count * 100 / denominator, 2) if denominator else 0.0

def display_count(label, count, denominator, sortie=None):
    if sortie is None:
        sortie = sys.stdout
    percentage = calculate_percentage(count, denominator)
    print(f"{label}: {count} ({percentage}%)", file=sortie)

def execute_choice(choice, results, sortie=None):
    if sortie is None:
        sortie = sys.stdout
    total_reads = results["total_reads"]
    mapping_stats = results["mapping_stats"]
    cigar_base_counts = results["cigar_base_counts"]
    cigar_read_counts = results["cigar_read_counts"]

    if choice == "a":
        print("\n~~~~~ MAPPING SUMMARY ~~~~~", file=sortie)
        display_count("Total reads", total_reads, total_reads, sortie)
        display_count("Mapped reads (total)",
                      mapping_stats["total_mapped"], total_reads, sortie)
        display_count("Primary reads",
                      mapping_stats["primary_reads"], total_reads, sortie)
        display_count("Secondary reads",
                      mapping_stats["secondary_reads"], total_reads, sortie)
        display_count("Supplementary reads",
                      mapping_stats["supplementary_reads"], total_reads, sortie)
        display_count("Mapped reads (primary)", mapping_stats["primary_mapped"],
                      mapping_stats["primary_reads"], sortie)
        display_count("Unmapped reads (primary)", mapping_stats["primary_unmapped"],
                      mapping_stats["primary_reads"], sortie)
        for label, key in (
                ("Reads properly paired", "properly_paired"),
                ("Discordant reads", "discordant_reads"),
                ("Unmapped mate", "singletons"),
                ("Interchromosomal pairs", "inter_chromosomal"),
                ("Interchromosomal pairs (MAPQ >= 5)", "inter_chromosomal_mapq5"),
        ):
            display_count(label, mapping_stats[key],
                          mapping_stats["primary_reads"], sortie)
        for label, key in (("Duplicates", "duplicates"),
                           ("Failed QC reads", "qc_failed")):
            display_count(label, mapping_stats[key], total_reads, sortie)

    elif choice == "b":
        print("\n~~~~~ DECODING FLAGS ~~~~~", file=sortie)
        for flag, count in sorted(results["flag_count_mapped"].items()):
            properties = decodeFlag(flag)
            print("\nFLAG:", flag, file=sortie)
            print("Number of reads:", count, file=sortie)
            print("Binary:", "".join(flagBinary(flag)), file=sortie)
            print("Properties:", file=sortie)
            for property_name, value in properties.items():
                if value == 1:
                    key_properties, explanation = flag_descriptions[
                        property_name
                    ].split(":", 1)
                    if getattr(sortie, "isatty", lambda: False)():
                        key_properties = f"\033[1m{key_properties}\033[0m"
                    print(
                        f" - {key_properties}:{explanation}",
                        file=sortie,
                    )

    elif choice == "c":
        print("\n~~~~~ READS DISTRIBUTION ~~~~~", file=sortie)
        hist(results["position_counts"], sortie=sortie)

    elif choice == "d":
        print("\n~~~~~ READS QUALITY ~~~~~", file=sortie)
        hist(results["quality_counts"], sortie=sortie)

    elif choice == "e":
        base_counts = {
            operation: cigar_base_counts.get(operation, 0)
            for operation in CIGAR_OPERATIONS
        }
        read_counts = {
            operation: cigar_read_counts.get(operation, 0)
            for operation in CIGAR_OPERATIONS
        }
        total_cigar_length = sum(base_counts.values())
        print("\n~~~~~ CIGAR DISTRIBUTION BY BASES ~~~~~", file=sortie)
        hist(
            base_counts,
            sortie=sortie,
            denominator=total_cigar_length,
            category_label="Operation",
            value_label="Bases",
        )
        print("\n~~~~~ CIGAR DISTRIBUTION BY READS ~~~~~", file=sortie)
        print(
            "Each read is counted once for each operation it contains; "
            "percentages can total more than 100%.",
            file=sortie,
        )
        hist(
            read_counts,
            sortie=sortie,
            denominator=mapping_stats["primary_mapped"],
            category_label="Operation",
            value_label="Reads",
        )

def write_report(file_name, sam_file, results, choices):
    with open(file_name, "w", encoding="utf-8") as report:
        print("Analysing SAM file:", sam_file, file=report)
        for choice in choices:
            execute_choice(choice, results, report)

#### Main function ####
valid_options = "abcde"

def main(argv):
    manual = False
    direct_options = []
    sam_file = None
    output_file = None
    position_interval = 100000
    mapq_interval = 10
    show_help = False
    index = 0
    while index < len(argv):
        argument = argv[index]
        if argument in ("-h", "--help"):
            show_help = True
            index += 1
        elif argument in ("-m", "--manual"):
            manual = True
            index += 1
        elif re.fullmatch(r"-m[a-e]+", argument):
            manual = True
            for letter in argument[2:].lower():
                if letter not in valid_options:
                    sys.exit(f"Error: Unknown option'{letter}' in "
                             f"'{argument}' (possible options: "
                             f"{', '.join(valid_options)}).")
                if letter not in direct_options:   # avoid duplicates (-maa)
                    direct_options.append(letter)
            index += 1
        elif argument in ("--position-interval", "--mapq-interval"):
            if index + 1 >= len(argv):
                sys.exit(f"Error: required value after '{argument}'.")
            try:
                interval = int(argv[index + 1])
            except ValueError:
                sys.exit(f"Error: '{argument}' must be a positive integer.")
            if interval <= 0:
                sys.exit(f"Error: '{argument}' must be a positive integer.")
            if argument == "--position-interval":
                position_interval = interval
            else:
                mapq_interval = interval
            index += 2
        elif argument in ("-i", "--input", "-o", "--output"):
            if index + 1 >= len(argv):
                sys.exit(f"Error: required value after '{argument}'.")
            value = argv[index + 1]
            if argument in ("-i", "--input"):
                if sam_file is not None:
                    sys.exit("Error: several input files.")
                sam_file = value
            else:
                output_file = value
            index += 2
        elif argument.startswith("-"):
            sys.exit(f"Error: Unknown option '{argument}'.")
        elif sam_file is None:
            sam_file = argument
            index += 1
        else:
            sys.exit(f"Error : unexpected argument '{argument}'.")
    if show_help:
        print(HELP_TEXT)
        return
    if sam_file is None:
        sys.exit("Use : SamReader.py [-i/--input] <input_file.sam> "
                 "[-o/--output <output_file.txt>] "
                 "[--position-interval <pb>] [--mapq-interval <score>] "
                 "[-m/--manual | -m<a-e>...] [-h/--help]")

    checkFileExistence(sam_file)

    # Read file : counting
    results = analyzeMapping(
        sam_file,
        interval_size=position_interval,
        mapq_size=mapq_interval,
    )

    selected_options = []
    if manual:
        print("Analysing SAM file:", sam_file)
        if direct_options:
            selected_options.extend(direct_options)
            for choice in direct_options:
                execute_choice(choice, results)
        else:
            while True:
                user_input = input(
                    "\nMenu:\na) Counting mapped and unmapped reads"
                    "\nb) FLAG properties"
                    "\nc) Reads distribution"
                    "\nd) Reads quality"
                    "\ne) CIGAR distribution"
                    "\nEnter option choice (a-e, or q to quit; "
                    "multiple choices are allowed, e.g. bc): "
                ).strip().lower()
                if user_input == "q":
                    break
                if (not user_input
                        or any(letter not in valid_options for letter in user_input)):
                    print("Invalid choice. Enter a-e or q.")
                    continue
                for choice in dict.fromkeys(user_input):
                    selected_options.append(choice)
                    execute_choice(choice, results)

    if output_file is not None:
        report_choices = selected_options if manual else list(valid_options)
        write_report(output_file, sam_file, results, report_choices)

############### LAUNCH THE SCRIPT ###############
if __name__ == "__main__":
    main(sys.argv[1:])
