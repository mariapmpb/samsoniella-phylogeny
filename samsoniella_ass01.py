import urllib.request
import time
import subprocess
import sys
import toytree
import toyplot
from concatenate import *
import re
import toyplot.pdf
import math
from datetime import datetime

# Função para extrain os accn por gene de um ficheiro txt

genes = ["SSU", "LSU", "TEF", "RPB1", "RPB2"]


def get_accn(txt_file):
    accessions = {gene: [] for gene in genes}
    gene = ""
    with open(txt_file) as f:
        for line in f:
            line = line.strip()
            if not line:  # passar á frente as linhas vazias
                continue
            if line in genes:
                gene = line
            else:
                if gene:
                    accessions[gene].append(line)
    return accessions


def efetch_by_accession_n(accessions, gene_name):
    """
    Faz fetch ao GenBank para uma lista de accesion numbers
    Retorna sequencias e guarda num ficheiro FASTA por gene
    """

    ids = ",".join(accessions)
    url_efetch = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id={ids}&rettype=fasta"

    with urllib.request.urlopen(url_efetch) as f:
        fasta = f.read().decode("utf-8")

    # Guardar ficheiro fasta por gene
    filename = f"{gene_name}.fasta"
    with open(filename, "w") as f:
        f.write(fasta)



    print(f"[{gene_name}] {len(accessions)} sequências : {filename}")


# Alinhamento com MAFFT

def exc_mafft(input_fasta):
    input_path = Path(input_fasta)
    output_path = input_path.with_name(f"{input_path.stem}_aligned.fasta")

    cmd = ["mafft", "--auto", "--quiet", str(input_path)]

    with open(output_path, "w", encoding="utf-8") as out:
        subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True, check=True)

    return output_path


def run_model_test(aligned_fasta):
    """""
    Corre o ModelTest-NG sobre um ficheiro alinhado
    Retorna o melhor mdeolo segundo o BIC
    """""

    input_path = Path(aligned_fasta)
    output_prefix = input_path.with_suffix("")

    cmd = ["modeltest-ng", "--input", str(input_path), "--output", str(output_prefix), "--datatype", "nt"]

    subprocess.run(cmd, check=True)
    result_file = Path(f"{output_prefix}.out")
    best_model = parse_best_model(result_file)

    return best_model


def parse_best_model(out_file):
    """""
    Lê o ficheiro de out do ModelTest
    Extrair o melhor através modelo segundo o BIC
    """
    with open(out_file) as f:
        for line in f:
            if "Best model according to BIC" in line:
                next(f)
                next_line = next(f).strip()
                return next_line.split()[1]
    return None


def read_gene_lengths(partitions_file):
    """
    Le o ficheiro de partições e extrai o comprimento de cada gene
    """
    gene_lengths = {}
    with open(partitions_file) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            gene, positions = line.split("=")
            gene = gene.strip()
            start, end = positions.strip().split("-")
            gene_lengths[gene] = int(end) - int(start) + 1
    return gene_lengths


def create_partition_bestmodel_file(gene_lengths, best_models, partitions_file):
    """""
    Cria o ficheiro de partições para o RAXML-ng com o melhor modelo por gene

    """""
    start = 1
    with open(partitions_file, "w") as part:
        for gene in genes:
            end = start + gene_lengths[gene] - 1
            model = best_models[gene]
            part.write(f"{model}, {gene} = {start}-{end}\n")
            start = end + 1


def exc_raxml_ng(input_fasta, partition_file, prefix=None):
    """""
    Recebe um FASTA alinhado concatenado e gera árvore de ML com bootstrap



    """""
    input_path = Path(input_fasta)

    if prefix is None:
        prefix = input_path.stem

    cmd = ["raxml-ng", "--all", "--msa", str(input_path), "--model", str(partition_file), "--prefix",
           f"aligned_fasta/{prefix}", "--seed", "2",
           "--threads", "2", "--bs-trees", "1000", "--bs-metric", "fbp,tbe"]
    subprocess.run(cmd, check=True)


def normalize_support_tree(input_tree, output_tree=None):
    """
    Normaliza os nomes dos taxa no ficheiro de suporte do RAxML

    """
    input_path = Path(input_tree)

    if output_tree is None:
        output_path = input_path.with_name(f"{input_path.stem}_clean{input_path.suffix}")
    else:
        output_path = Path(output_tree)

    tre = toytree.tree(str(input_path))

    for node in tre.traverse():
        if node.is_leaf():
            node.name = (
                node.name
                .replace(".", "_")
                .replace(" ", "_")
                .replace("-", "_")
            )

    tre.write(str(output_path))

    print(f"Árvore RAxML normalizada: {output_path}")
    return output_path


def limpar_fasta_headers(input_fasta):
    input_path = Path(input_fasta)
    cleaned_path = input_path.with_name(f"{input_path.stem}_clean.fasta")

    with open(input_path, "r", encoding="utf-8") as fin, open(cleaned_path, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                header = line[1:].strip()
                header = re.sub(r"[^A-Za-z0-9_]", "_", header) #regex dos nomes
                fout.write(f">{header}\n")
            else:
                fout.write(line)

    return cleaned_path


# Função mrbayes com seqmagik para converter fasta-nexus

def fasta_to_nexus(input_fasta,gene_lengths):
    """
    Função que recebe um ficheiro fasta
    Converte o ficheiro fasta em ficheiro nexus
    Acrescenta um bloco de código com comandos para correr mrbayes automaticamente no final do ficheiro nexus
    Retorna o ficheiro nexus com o bloco de código
    """
    cleaned_fasta = limpar_fasta_headers(input_fasta)
    input_path = Path(cleaned_fasta)
    output_path = Path(input_path).with_suffix(".nex")

    cmd = ["seqmagick", "convert", "--output" ,"nexus", "--alphabet", "dna", str(input_path), str(output_path)]

    subprocess.run(cmd, check=True)


    with open(output_path, "r") as f:
        content = f.read()
    content = content.replace("'", "")


    # Calculo das posições de partições
    start = 1
    partition_ranges = []
    gene_names = []
    for gene in genes:
        end = start + gene_lengths[gene] - 1
        partition_ranges.append(f"charset {gene} = {start}-{end};")
        gene_names.append(gene)
        start = end + 1

    mrbayes_block = f"""
        begin mrbayes;
        set autoclose=yes;
        outgroup HUA772_Akanthomyces_aculeatus;
        {chr(10).join(partition_ranges)}
        partition genes = 5: {", ".join(gene_names)};
        set partition=genes;
        mcmc ngen= 2000000 printfreq=1000 samplefreq=100 diagnfreq=1000 nchains=4 savebrlens=yes filename={input_path.stem};
        sumt filename={input_path.stem};
        end;  
        """

    # ngen = numero de gerações
    # samplefreq = 100 garante que uma árvore é guardade a cada 100 gerações
    # nchains = 4 evita que a análise fique presa em picos locais de probabilidade
    with open(output_path, "a") as f:
        f.write(content.rstrip()+ "\n\n" + mrbayes_block)
    return output_path


def exec_mrbayes(input_fasta, gene_lengths,):
    nex_file = fasta_to_nexus(input_fasta, gene_lengths)
    subprocess.run(["mb", str(nex_file)], check=True)






# Construção da árvore com Toytree

OUTGROUPS = [
    "HUA772_Akanthomyces_aculeatus",
    "HUA186145_A__aculeatus"
]


def safe_support(value):
    """
    Converte valores de suporte para float.
    Se o valor for inexistente, inválido ou NaN, devolve 0.
    """
    if value is None:
        return 0

    try:
        value = float(value)
        if math.isnan(value):
            return 0
        return value
    except (TypeError, ValueError):
        return 0


def parse_mrbayes_con_tree(con_tre_path):
    """
    Extrai posterior probabilities do ficheiro .con.tre do MrBayes.
    Usa apenas os valores [&prob=...] dos nós internos.
    """

    with open(con_tre_path, "r", encoding="utf-8") as f:
        content = f.read()

    translate = {}
    translate_match = re.search(
        r"translate\s+(.*?);",
        content,
        re.DOTALL | re.IGNORECASE
    )

    if translate_match:
        for line in translate_match.group(1).splitlines():
            line = line.strip().rstrip(",")
            if not line:
                continue

            parts = line.split(maxsplit=1)
            if len(parts) == 2:
                num = parts[0].strip()
                name = parts[1].strip().rstrip(",")
                translate[num] = name

    tree_match = re.search(
        r"tree\s+con_\S+\s*=\s*(?:\[&[URur]\]\s*)?(.*?);",
        content,
        re.DOTALL | re.IGNORECASE
    )

    if not tree_match:
        raise ValueError("Árvore de consenso não encontrada no ficheiro MrBayes.")

    tree_str = tree_match.group(1)

    def internal_prob_to_label(match):
        annotation = match.group(1)
        prob_match = re.search(r"prob=([0-9.eE+-]+)", annotation)
        if prob_match:
            return ")" + prob_match.group(1)
        return ")"

    tree_str = re.sub(r"\)\[&([^\]]*)\]", internal_prob_to_label, tree_str)
    tree_str = re.sub(r"\[&[^\]]*\]", "", tree_str)

    for num, name in sorted(translate.items(), key=lambda x: -len(x[0])):
        tree_str = re.sub(
            rf"(?<![A-Za-z0-9_.]){re.escape(num)}(?![A-Za-z0-9_.])",
            name,
            tree_str
        )

    temp_path = Path(con_tre_path).with_suffix(".parsed_for_toytree.tre")

    with open(temp_path, "w", encoding="utf-8") as f:
        f.write(tree_str + ";\n")

    tre = toytree.tree(str(temp_path))
    tre = tre.root(*OUTGROUPS)

    mrbayes_support = {}
    all_leaves = frozenset(tre.get_tip_labels())

    for node in tre.get_nodes():
        if node.is_leaf() or node.is_root():
            continue

        tips = frozenset(leaf.name for leaf in node.get_leaves())
        complement = all_leaves - tips

        bpp = safe_support(node.support)
        if bpp == 0:
            bpp = safe_support(node.name)

        if bpp > 0:
            mrbayes_support[tips] = bpp
            mrbayes_support[complement] = bpp

    print(f"Clados MrBayes com BPP extraídos: {len(mrbayes_support)}")
    return mrbayes_support


def clean_tip_labels(tree):
    """
    Remove underscores dos nomes para melhorar a leitura da árvore.
    """
    for node in tree.traverse():
        if node.is_leaf():
            node.name = node.name.replace("_", " ")
    return tree


def tree_construct(raxml_path, mrbayes_con_path, output_pdf=None):
    """
    Constrói a árvore final:
    - usa a topologia de ML do RAxML-NG;
    - extrai bootstrap dos nós da árvore RAxML;
    - extrai posterior probabilities do ficheiro .con.tre do MrBayes;
    - apresenta labels no formato BS/BPP;
    - mostra apenas nós com bootstrap >= 75.
    """

    if output_pdf is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        output_pdf = f"arvore_filogenetica_samsoniella_{timestamp}.pdf"

    main_tre = toytree.tree(raxml_path)
    main_tre = main_tre.root(*OUTGROUPS)
    main_tre = main_tre.ladderize(False)

    mrbayes_support = parse_mrbayes_con_tree(mrbayes_con_path)

    node_labels = []
    matches = 0
    total_internal = 0

    for node in main_tre.get_nodes():
        label = ""

        if not node.is_leaf() and not node.is_root():
            total_internal += 1

            bs = safe_support(node.support)
            tips = frozenset(leaf.name for leaf in node.get_leaves())
            bpp = mrbayes_support.get(tips)

            if bpp is not None:
                matches += 1

            if bs >= 75:
                if bpp is not None:
                    label = f"{int(bs)}/{float(bpp):.2f}"
                else:
                    label = f"{int(bs)}/-"

        node_labels.append(label)

    print(f"Clados RAxML internos: {total_internal}")
    print(f"Matches RAxML/MrBayes: {matches}")

    main_tre = clean_tip_labels(main_tre)
    num_taxa = len(main_tre.get_tip_labels())

    canvas = toyplot.Canvas(
        width=2200,
        height=num_taxa * 85,
        style={"background-color": "white"}
    )

    axes = canvas.cartesian()
    axes.show = False

    main_tre.draw(
        axes=axes,
        layout="r",
        node_labels=node_labels,
        node_markers=None,
        node_sizes=0,
        node_labels_style={
            "font-size": "8px",
            "fill": "#003366",
            "font-weight": "bold",
            "baseline-shift": "30px",
            "text-anchor": "middle",
            "stroke": "white",
            "stroke-width": "2px",
        },
        tip_labels_style={
            "font-size": "10px"
        },
        edge_widths=3,
        use_edge_lengths=True,
        tip_labels=True
    )

    toyplot.pdf.render(canvas, output_pdf)
    print(f"Árvore guardada em {output_pdf}")

    return canvas

def main():
    if len(sys.argv) < 2:
        print("Uso: python3 script.py (fetch|align|align_all|model_test|concat|raxml|mrbayes)")
        raise SystemExit(2)

    comando = sys.argv[1]

    if comando == "fetch":
        # verificação dos argumentos
        if len(sys.argv) < 3:
            raise SystemExit(2)
        accessions = get_accn(sys.argv[2])
        for gene in genes:
            print(f"  {gene}: {len(accessions[gene])} sequências")
            efetch_by_accession_n(accessions[gene], gene)
            time.sleep(1)  # para o ncbi n bloquear

    elif comando == "align":
        if len(sys.argv) < 3:
            raise SystemExit(2)
        exc_mafft(sys.argv[2])

    elif comando == "align_all":  # Ver esta oq se passa
        for gene in genes:
            exc_mafft(f"{gene}.fasta")

    elif comando == "model_test":
        modelos = {}
        for gene in genes:
            modelos[gene] = run_model_test(f"aligned_fasta/{gene}_aligned.fasta")

        print("\nMelhores modelos por gene:")
        for gene, modelo in modelos.items():
            print(f"{gene}: {modelo}")



    elif comando == "concat":
        if len(sys.argv) < 3:
            raise SystemExit(2)
        article_path = sys.argv[2]

        article_df = extract_table(article_path)
        article_dict = create_article_dict(article_df)
        #article_df = corrigir_erros(article_df)
        fasta_dict = create_fasta_dict("aligned_fasta")

        create_concatenated_fasta("aligned_fasta/concat.fasta", article_dict, fasta_dict,
                                  "aligned_fasta/partitions.txt")

    elif comando == "make_partitions_bestmodel":
        gene_lengths = read_gene_lengths("aligned_fasta/partitions.txt")
        best_models = {}
        for gene in genes:
            best_models[gene] = parse_best_model(Path(f"aligned_fasta/{gene}_aligned.out"))

        create_partition_bestmodel_file(gene_lengths, best_models, "aligned_fasta/partitions_models.txt")

    elif comando == "raxml":
        if len(sys.argv) < 3:
            raise SystemExit(2)
        exc_raxml_ng(sys.argv[2], "aligned_fasta/partitions_models.txt")

    elif comando == "clean_support":
        if len(sys.argv) < 3:
            raise SystemExit(2)

        normalize_support_tree(sys.argv[2])

    elif comando == "mrbayes":
        if len(sys.argv) < 3:
            raise SystemExit(2)
        gene_lengths = read_gene_lengths("aligned_fasta/partitions.txt")
        exec_mrbayes(sys.argv[2], gene_lengths)

    elif comando == "tree":
        if len(sys.argv) < 4:
            raise SystemExit(2)
        tree_construct(sys.argv[2], sys.argv[3])



    else:
        # print(f"Comando desconhecido: {comando}")
        raise SystemExit(2)


if __name__ == "__main__":
    main()

