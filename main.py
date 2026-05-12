import random

#region Must haves

ids = []

aminoacid_map = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}


complement_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}


def generate_sequence(length):
    nucleotides = ['A', 'C', 'G', 'T']
    return [random.choice(nucleotides) for _ in range(length)]


# Funkcja zastępująca format_fasta. Robi to samo ale dodatkowo od razu zapisuje do pliku
def write_fasta(seq_id, description, combined, filename, mode='w'):
    header = f">{seq_id}"
    if description:
        header += f" {description}"

    with open(filename, mode) as f:
        f.write(header + "\n")
        line_width = 80
        pos = 0
        while pos < len(combined):
            f.write("".join(combined[pos:pos + line_width]) + "\n")
            pos += line_width
        f.write("")

def calculate_stats(sequence: str):
    length = len(sequence)
    counts = {
        "A": sequence.count("A"),
        "C": sequence.count("C"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
    }
    
    ratio = (counts['G'] + counts['C']) / length * 100
    
    return {
        'A': counts['A'] / length * 100,
        'C': counts['C'] / length * 100,
        'G': counts['G'] / length * 100,
        'T': counts['T'] / length * 100,
        'Ratio': ratio,
    }

def insert_name(sequence, name):

    insert_pos = random.randint(0, len(sequence))
    name_lower = name
    return sequence[:insert_pos] + list(name_lower) + sequence[insert_pos:], insert_pos

#endregion

def print_stats(stats):
    print("\nSequence statistics:")
    for nuc in ('A', 'C', 'G', 'T'):
        print(f"  {nuc}: {stats[nuc]:.2f}%")
    print(f"  GC content: {stats['Ratio']:.2f}%")





def get_sequence_length():
    length = -1
    while not (1 <= length <= 100000):
        try:
            length = int(input("Enter sequence length [1-100000]: "))
            if not (1 <= length <= 100000):
                print("Error: length must be between 1 and 100000.")
        except ValueError:
            print("Error: please enter a valid integer.")
    return length


def get_sequence_id():
    seq_id = input("Enter sequence ID (no whitespace): ")

    while not seq_id or any(c.isspace() for c in seq_id):
        if (seq_id in ids): 
            print("Error: there is already sequence with such id.")
            continue
        print("Error: ID cannot be empty or contain whitespace.")
        seq_id = input("Enter sequence ID (no whitespace): ")
    return seq_id


def get_user_name():
    name = input("Enter your name (to embed in sequence): ")

    while not name:
        print("Error: name cannot be empty.")
        name = input("Enter your name (to embed in sequence): ")
    return name




#Dodatkowe podpunkty

def get_complement(sequence):
    return [complement_map.get(c, c) for c in sequence]

def get_repeat_count():
    count = 0
    while not (1 <= count <= 10):
        try:
            count = int(input("How many sequences to generate? [1-10]: "))
            if not (1 <= count <= 10):
                print("Error: number must be between 1 and 10.")
        except ValueError:
            print("Error: please enter a valid integer.")
    return count


def get_filename():
    filename = input("Enter output filename (without extension): ")
    while not filename:
        print("Error: filename cannot be empty.")
        filename = input("Enter output filename (without extension): ")
    if not filename.endswith(".fasta"):
        filename += ".fasta"
    return filename

def choices():
    filename = get_filename()
    count = get_repeat_count()
    for i in range(count):
        print(f"\n--- Sequence {i + 1}/{count} ---")
        mode = 'w' if i == 0 else 'a'
        generate_one(filename, mode)

def get_translation(id, sequence: str):
    target = ""
    seq = ""
    for letter in sequence:
        if (letter.isupper()):
            seq += (letter)
        if(len(seq) == 3):
            target += aminoacid_map[seq]
            seq = ""
    return (target, (id + "_aminoacid"))

def get_distribution():
    weights = {}
    nucleotides = ['A', 'C', 'G', 'T']
    for nuc in nucleotides:
        val = None
        while val is None:
            try:
                val = float(input(f"  Stosunek {nuc}: "))
                if val < 0:
                    print("Error: wartość musi być nieujemna.")
                    val = None
            except ValueError:
                print("Error: podaj liczbę.")
        weights[nuc] = val
    total = sum(weights.values())
    if total == 0:
        print("Error: wszystkie wartości wynoszą 0.")
        return get_distribution()
    return {nuc: w / total for nuc, w in weights.items()}

def in_silico_transciption(transciption):
    res = ""
    for i in transciption:
        if i == "T":
            res += "U"
        else:
            res += i
    return res

def defineDistribution(length):
    print("\nPodaj stosunek każdego nukleotydów")
    weights = get_distribution()
    nucleotides = list(weights.keys())
    population_weights = [weights[n] for n in nucleotides]
    print("  Dystrybucja: " + ", ".join(f"{n}: {w*100:.2f}%" for n, w in weights.items()))
    sequence = random.choices(nucleotides, weights=population_weights, k=length)
    return sequence

#fumckja generująca pojedyńczą sekwencje

def generate_one(filename, mode='w'):

    length = get_sequence_length()
    seq_id = get_sequence_id()
    description = input("Enter sequence description (optional, press Enter to skip): ")
    name = get_user_name()

    use_dist = input("Użyć własnej dystrybucji nukleotydów? [t/tak]: ").strip().lower()
    if use_dist in ('t', 'tak'):
        sequence = defineDistribution(length)
    else:
        sequence = generate_sequence(length)

    stats = calculate_stats(sequence)
    combined, insert_pos = insert_name(sequence, name)

    write_fasta(seq_id, description, combined, filename, mode)

    in_silico = in_silico_transciption(sequence)
    write_fasta(seq_id + "_in_silice", "RNA transciption", in_silico, filename, 'a')

    complement = get_complement(sequence)
    write_fasta(seq_id + "_compl", "complementary strand", complement, filename, 'a')

    aa_sequence, aa_id = get_translation(seq_id, "".join(combined))
    write_fasta(aa_id, "protein translation", list(aa_sequence), filename, 'a')

    print(f"\nSequence saved to: {filename}")
    print(f"Name '{name}' embedded at position {insert_pos} (shown in lowercase).")
    print_stats(stats)


def main():
    print("=== Random DNA Sequence Generator ===\n")
    choices()

    


if __name__ == "__main__":
    main()
