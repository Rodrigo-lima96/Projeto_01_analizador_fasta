"""
Projeto 1 — Analisador FASTA com Download de COI do NCBI
Autor: Rodrigo de Lima
Descrição: Baixa sequências COI de um organismo via NCBI, analisa e gera relatório CSV com estatísticas basicas.
"""

import os
from Bio import Entrez, SeqIO
import csv

# ========== CONFIGURAÇÕES ==========
EMAIL = "rodrigo-l@outlook.com" 
ORGANISMO = "Drosophila melanogaster"
NUM_SEQUENCIAS = 100

# Diretório do projeto (pasta onde está o script)
DIRETORIO_PROJETO = os.path.dirname(os.path.abspath(__file__))

# Caminhos para salvar arquivos, sempre dentro da pasta do projeto
PASTA_DATA = os.path.join(DIRETORIO_PROJETO, "data")
PASTA_RESULTS = os.path.join(DIRETORIO_PROJETO, "results")
ARQUIVO_FASTA = os.path.join(PASTA_DATA, "coi_seqs.fasta")
ARQUIVO_CSV = os.path.join(PASTA_RESULTS, "relatorio_coi.csv")

# Cria pastas, se não existirem
os.makedirs(PASTA_DATA, exist_ok=True)
os.makedirs(PASTA_RESULTS, exist_ok=True)

# ========== 1. Função para baixar sequências do NCBI ==========

def baixar_coi(n_seqs, organismo, arquivo_saida):
    """
    Consulta o NCBI e baixa sequências do gene COI para o organismo especificado.
    Salva as sequências no formato FASTA.
    """
    Entrez.email = EMAIL
    print(f"Buscando {n_seqs} sequências COI para '{organismo}'...")

    query = f'{organismo}[Organism] AND COI[Gene]'
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=n_seqs)
    record = Entrez.read(handle)
    ids = record['IdList']
    handle.close()

    if not ids:
        print("Nenhuma sequência encontrada.")
        return

    # Efetua o download das sequências no formato FASTA
    handle = Entrez.efetch(db="nucleotide", id=ids, rettype="fasta", retmode="text")
    seqs = list(SeqIO.parse(handle, "fasta"))
    handle.close()

    SeqIO.write(seqs, arquivo_saida, "fasta")
    print(f"{len(seqs)} sequências salvas em '{arquivo_saida}'")

# ========== 2. Ler arquivo multifasta manualmente ==========

def ler_multifasta(caminho):
    """
    Lê um arquivo multifasta e retorna uma lista de tuplas: (id, sequência).
    """
    sequencias = []
    id_atual = ''
    seq_atual = ''
    with open(caminho, 'r') as arquivo:
        for linha in arquivo:
            linha = linha.strip()
            if linha.startswith('>'):
                if id_atual and seq_atual:
                    sequencias.append((id_atual, seq_atual))
                id_atual = linha[1:]  # Remove o símbolo '>'
                seq_atual = ''
            else:
                seq_atual += linha.upper()
        if id_atual and seq_atual:
            sequencias.append((id_atual, seq_atual))
    return sequencias

# ========== 3. Funções auxiliares ==========

def calcular_percentuais(sequencia):
    """
    Calcula a porcentagem de cada base (A, T, C, G) na sequência.
    """
    total = len(sequencia)
    return {
        "A": round(sequencia.count("A") / total * 100, 2),
        "T": round(sequencia.count("T") / total * 100, 2),
        "C": round(sequencia.count("C") / total * 100, 2),
        "G": round(sequencia.count("G") / total * 100, 2),
    } if total > 0 else {"A": 0, "T": 0, "C": 0, "G": 0}

def desvio_percentuais(percentuais):
    """
    Mede o quão distante os percentuais estão de uma distribuição equilibrada (25% para cada base).
    """
    media = sum(percentuais.values()) / 4
    return sum(abs(p - media) for p in percentuais.values())

def gerar_relatorio_csv(dados, caminho_saida):
    """
    Gera um arquivo CSV com ID, tamanho e percentual de cada base.
    """
    with open(caminho_saida, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(["ID", "Tamanho", "A (%)", "T (%)", "C (%)", "G (%)"])
        writer.writerows(dados)

# ========== 4. Função principal ==========

def main():
    print("Iniciando análise...\n")

    # Passo 1: Download
    baixar_coi(NUM_SEQUENCIAS, ORGANISMO, ARQUIVO_FASTA)

    # Passo 2: Leitura das sequências
    sequencias = ler_multifasta(ARQUIVO_FASTA)
    if not sequencias:
        print("Erro: Nenhuma sequência carregada.")
        return

    # Inicialização das variáveis de análise
    dados_relatorio = []
    mais_a = ("", "", -1)
    maior_seq = ("", "", -1)
    mais_equilibrada = ("", "", float("inf"), {})

    # Passo 3: Processamento de cada sequência
    for id_seq, seq in sequencias:
        percentuais = calcular_percentuais(seq)
        qtd_a = seq.count('A')
        tamanho = len(seq)
        desvio = desvio_percentuais(percentuais)

        # Sequência com mais adenina
        if qtd_a > mais_a[2]:
            mais_a = (id_seq, seq, qtd_a)

        # Sequência mais longa
        if tamanho > maior_seq[2]:
            maior_seq = (id_seq, seq, tamanho)

        # Sequência mais equilibrada
        if desvio < mais_equilibrada[2]:
            mais_equilibrada = (id_seq, seq, desvio, percentuais)

        # Adiciona linha ao relatório
        dados_relatorio.append([
            id_seq,
            tamanho,
            percentuais["A"],
            percentuais["T"],
            percentuais["C"],
            percentuais["G"],
        ])

    # Exibição dos resultados
    print(f"Sequência com mais adenina (A): {mais_a[0]} ({mais_a[2]} A's)")
    print(f"Sequência mais longa: {maior_seq[0]} ({maior_seq[2]} bases)")
    print(f"Sequência mais equilibrada: {mais_equilibrada[0]}")
    for base, valor in mais_equilibrada[3].items():
        print(f"  {base}: {valor}%")

    # Salvar relatório
    gerar_relatorio_csv(dados_relatorio, ARQUIVO_CSV)
    print(f"\nRelatório salvo em: {ARQUIVO_CSV}")

# ========== Execução direta ==========
if __name__ == "__main__":
    main()
