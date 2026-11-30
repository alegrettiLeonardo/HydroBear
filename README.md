# WEG_jb

Projeto em Fortran moderno para solver de mancais hidrodinâmicos com evolução para THD.

## Lote atual

Este pacote contém:

- malha estruturada 2D em `(theta, z)`
- geometria do filme com excentricidade e desalinhamento
- propriedades do óleo dependentes da temperatura
- solver de Reynolds 2D por volumes finitos + SOR + cavitação Swift-Stieber
- solver de Energia 2D por volumes finitos + upwind + SOR
- rede térmica equivalente para carcaça e convecção externa
- integrais globais: forças, vazão lateral e perda por atrito
- orquestrador THD para uma posição fixa do eixo

## Compilação

```bash
make
```

Modo debug:

```bash
make debug
```

## Execução

```bash
./bin/weg_jb.x
```

## Testes e build reprodutível

Este repositório contém apenas o código-fonte (solver Fortran, testes e camada Python em `integration/`).
Relatórios de qualificação, decks de casos e dados de referência não fazem parte desta publicação.

```bash
make                    # Release IEEE-seguro (padrão)
make MODE=debug         # traps IEEE
make test               # unitário + Reynolds (21) + JFO (11) + energia (19) + entradas inválidas (33)
python tools/qualification/build.py --profile release-safe      # build com manifesto e SHA-256
```

No Windows (MinGW), use `mingw32-make`. Os testes de `integration/` exigem `HYDROBEAR_EXE` apontando para o executável
e, em parte, uma biblioteca externa (`sbcalc`) que não é distribuída aqui.

## Opções de geometria (rodada 8)

- `BEARING.pad_offset_deg` (padrão 0): gira rigidamente o padrão de sulcos/sapatas, no sentido de rotação.
  Exemplo: `n_pads = 1`, `pad_arc_deg = 357.5`, `pad_offset_deg = 180` representa um filme de 360° com uma linha de
  alimentação na junta horizontal a montante da carga (carga em −y, rotação em θ crescente).
- `QUALIFICATION.prescribed_position` (padrão `.false.`): resolve o filme na posição `ex_um/ey_um` do deck, sem busca de
  equilíbrio, e calcula K/C nessa posição (diagnóstico).

Com os valores padrão, os resultados são idênticos bit a bit aos da versão anterior.

Estado: uso diagnóstico. Transferência operacional de K/C bloqueada.
