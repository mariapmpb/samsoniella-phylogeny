from pathlib import Path
import pandas as pd

# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------- #
# extração dos nomes de espécies, strain numbers e accession numbers das tabelas localizadas nas páginas 4, 5 e 6 do artigo
# observação: devido a limitações no reconhecimento padronizado das informações nas três páginas, cada tabela deve ser tratada separadamente
#especificar na extração que temos que remover um acession number duplicado MT642603



def extract_table(article_path):
    df = pd.read_excel(article_path)

    # Remover linha 0 (cabeçalho duplicado com nomes dos genes)
    df = df.iloc[1:].reset_index(drop=True)

    # Renomear colunas
    df.columns = ['Species', 'Strain No.', 'SSU', 'LSU', 'TEF', 'RPB1', 'RPB2']

    # Limpar \n e espaços de todas as células
    df = df.map(lambda x: str(x).strip().replace('\n', '').strip() if pd.notna(x) else x)

    # Propagar o nome da espécie para as linhas seguintes da mesma espécie (células fundidas no Excel)
    df['Species'] = df['Species'].replace('nan', pd.NA).ffill()

    return df

def corrigir_erros(article_df):

    article_df = article_df.copy()

    # 1) Remover MT642603 no RPB1 para a strain A19502
    corr_mt642603 = (
        (article_df["Strain No."].astype(str).str.strip() == "A19502")
        & (article_df["RPB1"].astype(str).str.strip() == "MT642603")
    )
    article_df.loc[corr_mt642603, "RPB1"] = "-"

    # 2) Remover EU369086 no RPB2 (não existe no FASTA)
    corr_eu369086 = article_df["RPB2"].astype(str).str.strip() == "EU369086"
    article_df.loc[corr_eu369086, "RPB2"] = "-"

    return article_df


# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------- #
# criação de um dicionário com o conteúdo do article_df, cuja estrutura é
# article_df = {
#   strain_number: {
#     'species_name': info['Species'],
#     'genes': {
#         'gene1': info['SSU'],
#         'gene2': info['LSU'],
#         'gene3': info['TEF'],
#         'gene4': info['RPB1'],
#         'gene5': info['RPB2']
#     }
# }

def create_article_dict(article_df): #O erro é capaz de estar aqui
    article_dict = {
        row.Index: {
            'species_name': row.Species,
            'genes': {
                'SSU': row.SSU, 'LSU': row.LSU, 'TEF': row.TEF, 
                'RPB1': row.RPB1, 'RPB2': row.RPB2
            }
        }
        for row in article_df.set_index('Strain No.').itertuples()
    }
    

    return article_dict


# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------- #
# criação de um dicionário com descrição e sequência dos genes nos arquivos fasta, provenientes do banco de dados NCBI

def create_fasta_dict(fasta_folder):
    path = Path(fasta_folder)
    fasta_dict = {}
    for file in path.glob("*_aligned.fasta"):
        with open(file) as f:
            for line in f:
                if line.startswith('>'):
                    accession_number = line[1:9]
                    fasta_dict[accession_number] = {
                        'sequence': '',
                        'length': 0,
                        'description': line
                    }
                else:
                    fasta_dict[accession_number]['sequence'] += line.strip()
                    fasta_dict[accession_number]['length'] += len(line.strip())
    
    # print(fasta_dict) # debug
    return fasta_dict

# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------- #
# comparação de dicionários

def create_concatenated_fasta(fasta_file, article_dict, fasta_dict, partitions_file):
    gene_order = ["SSU","LSU","TEF","RPB1","RPB2"]

    #Calcular o comprimento de cada gene para saber quantos gaps serão necessários e gerar a info necessária para o ficheiro de partições
    gene_lengths = {}
    INVALIDOS = {'–', '-', 'nan', '', 'none'}

    for gene in gene_order:
        lengths = []
        for strain_number, info in article_dict.items():
            acc = str(info['genes'][gene]).strip()
            if acc.lower() not in INVALIDOS and acc in fasta_dict:
                lengths.append(fasta_dict[acc]['length'])

        if not lengths:
            raise ValueError(f"Sem sequências para o gene {gene}")

        gene_lengths[gene] = max(lengths)


    with open(fasta_file, 'w') as output:
        for strain_number, info in article_dict.items():
            species_name = info['species_name'].replace(" ", "_")
            output.write(f'>{strain_number.replace(" ", "")}_{species_name}\n')
            
            full_sequence = ""
            for gene in gene_order:
                acc = str(info['genes'][gene]).strip()

                # se existir sequência
                if acc.lower() not in INVALIDOS and acc in fasta_dict:  # ← corrigido
                    seq = fasta_dict[acc]['sequence']
                else:
                    # preencher com gaps
                    seq = 'N' * gene_lengths[gene]

                # garantir o tamanho correto
                if len(seq) < gene_lengths[gene]:
                    seq += 'N' * (gene_lengths[gene] - len(seq))
                elif len(seq) > gene_lengths[gene]:
                    seq = seq[:gene_lengths[gene]]

                full_sequence += seq

            output.write(f'{full_sequence}\n')

    #Criação do ficheiro de particoes
    start = 1

    with open(partitions_file, "w") as part:
        for gene in gene_order:
            end = start + gene_lengths[gene] - 1
            part.write(f"{gene} = {start}-{end}\n")
            start = end + 1

    return True
            
if __name__ == '__main__':
    article_df = extract_table("DataSet_Samsoniella.xlsx")
    #article_df = corrigir_erros(article_df)
    article_dict = create_article_dict(article_df)
    fasta_dict = create_fasta_dict('aligned_fasta')
    create_concatenated_fasta('aligned_fasta/concat.fasta',article_dict, fasta_dict, "aligned_fasta/partitions.txt")