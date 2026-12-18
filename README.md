# neg-cleaner — Biodossel/Bioinsecta

O neg-cleaner é um programa que limpa a contaminação de controle negativo dos dados de sequenciamento (Nanopore/DNA barcoding) usados no fluxo de trabalho do projeto Biodossel/Bioinsecta.

## Qual problema ele resolve

Em cada placa de sequenciamento, alguns poços são reservados como "controle negativo" — não deveriam conter DNA de nenhuma amostra real. Às vezes, por contaminação cruzada durante o processo, sequências que na verdade vieram desses poços de controle acabam aparecendo, por engano, nos poços com amostra. Isso pode fazer parecer que uma amostra teve um resultado que, na verdade, veio do controle negativo.

O neg-cleaner identifica esse "vazamento" e remove essas leituras contaminadas dos arquivos brutos de sequenciamento, gerando uma versão limpa de cada arquivo.

## Entrada

- `--demux-folder`: pasta com os `.fa` demultiplexados por placa, gerados pelo [ONTbarcoder](https://github.com/asrivathsan/ONTbarcoder). A placa é lida do terceiro campo do nome do arquivo (`campo_campo_PLACA_...`), e os poços de controle negativo são reconhecidos por terem `Neg` no nome.
- `--fastq-folder`: pasta com os fastqs brutos do sequenciamento (`.fastq.gz`), que serão limpos.

## Requisitos

- Python 3.10 ou mais recente
- Dependências listadas em `requirements.txt` (biopython, edlib, tqdm):

  ```
  pip install -r requirements.txt
  ```

## Como usar

```
python neg_cleaner.py --demux-folder "C:\caminho\para\Demultiplexed" --fastq-folder "C:\caminho\para\fastq_pass"
```

Saídas, na mesma pasta dos fastqs brutos:

- `<nome>_clean.fastq.gz` — um arquivo limpo para cada fastq (ex: `barcode01.fastq.gz` → `barcode01_clean.fastq.gz`). Os originais não são alterados.
- `dic_<data_hora>.txt` — registro das leituras identificadas como controle negativo em cada placa, para conferência.

### Ajustes opcionais

Só use se precisar mudar o comportamento padrão:

- `--output-dict "C:\caminho\dic.txt"` — escolhe onde salvar o arquivo de registro (`dic_...txt`), em vez do padrão.
- `--output-suffix "_limpo"` — troca o sufixo `_clean` dos arquivos gerados por outro texto de sua escolha.

## Estrutura do projeto

```
neg-cleaner/
├── neg_cleaner.py     # script único: parsing de args, pipeline completo
└── requirements.txt
```

## Como funciona

O programa roda em quatro etapas:

1. **Leitura da demultiplexação** — percorre os `.fa` gerados pelo ONTbarcoder e registra, para cada placa, os IDs de todas as leituras e, separadamente, os IDs das leituras dos poços de controle negativo.
2. **Assinaturas dos negativos** — localiza essas leituras de negativo nos fastqs brutos e extrai de cada uma um trecho da sequência (posições 50–100), que passa a servir como "assinatura" de contaminação da placa.
3. **Registro** — salva em `dic_<data_hora>.txt` os IDs e as assinaturas encontradas por placa.
4. **Limpeza** — para cada leitura dos fastqs brutos, identifica a placa a que pertence e verifica se a sequência contém alguma assinatura de negativo daquela placa, aceitando até 1 diferença (distância de edição ≤ 1). Leituras com correspondência são descartadas; as demais vão para o arquivo `_clean`. Os fastqs são processados em paralelo.
