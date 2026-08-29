# MedChem 3D Study — MVP

Aplicação web educacional de Química Medicinal/Farmacologia Molecular. O MVP abre complexos proteína–ligante reais, permite rotação/zoom, estilos moleculares, destaque do sítio, medição em Å e detecção **conservadora de candidatos geométricos** de interação.

## Como executar

O projeto não precisa de build. Como usa módulos JavaScript e `fetch`, sirva a pasta com um servidor HTTP local:

```bash
cd medchem-3d-mvp
python -m http.server 8080
```

Abra `http://localhost:8080` no navegador. É necessária conexão com a internet para baixar a biblioteca 3Dmol.js via CDN, estruturas do RCSB e propriedades opcionais do PubChem.

Alternativa com Node:

```bash
npx serve .
```

## O que já funciona

- Visualizador 3D WebGL com rotação, translação e zoom.
- Complexos reais: 4EY7 (AChE humana + donepezila/E20) e 3EML (A2A + ZM241385/ZMA).
- Carregamento de qualquer PDB legado disponível no RCSB pelo ID.
- Importação local de PDB, SDF, MOL, MOL2 e XYZ.
- Estilos: cartoon, sticks, space filling, surface; ligante em ball-and-stick/sticks/spheres.
- Destaque automático de resíduos a até 5 Å do ligante.
- Medição de dois átomos em Å.
- Candidatos geométricos de ligação de H, contato hidrofóbico e contato de Van der Waals.
- Painel “Modo Estudo” com explicação didática de cada contato.
- Propriedades do ligante via PubChem para presets, quando a API estiver disponível.
- Layout responsivo.

## Precisão científica e limitações

O arquivo PDB fornece coordenadas atômicas, mas normalmente não resolve todos os hidrogênios, estados de protonação, cargas e energias. Por isso, o MVP chama os resultados automáticos de **candidatos geométricos**. Ele não afirma que uma proximidade é uma interação energeticamente favorável.

Critérios implementados no MVP:

- H-bond candidato: heteroátomos N/O/S, 2,4–3,6 Å. Não verifica ângulo doador–H–aceptor.
- Hidrofóbica candidata: C/halogênio do ligante próximo a C de resíduos predominantemente apolares, 3,0–4,5 Å.
- vdW/proximidade: pares a 2,8–4,0 Å que não foram classificados acima.

Interações π–π, cátion–π e iônicas **não são inventadas** neste MVP. Uma versão seguinte deve usar percepção química do ligante (RDKit.js/OpenChemLib) e protonação/cargas explícitas para classificá-las com maior rigor.

## Dados externos

### RCSB PDB

Estruturas experimentais podem ser obtidas por:

`https://files.rcsb.org/download/<PDB_ID>.pdb`

O formato PDB legado não existe para todos os depósitos novos; para cobertura futura, migre o carregador para PDBx/mmCIF (`.cif`).

### PubChem PUG REST

O app usa a API PUG REST para propriedades pré-computadas:

`https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/<NOME>/property/MolecularFormula,MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,IsomericSMILES,Charge/JSON`

Para obter conformero 3D em SDF:

`https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/<NOME>/SDF?record_type=3d`

Respeite a política de uso do PubChem (não exceder 5 requisições por segundo).

## Arquitetura

- `index.html` — interface.
- `styles.css` — layout responsivo/dark UI.
- `js/app.js` — estado, 3Dmol.js, importação, medição e UI.
- `js/pdb.js` — parser PDB mínimo e utilidades geométricas.
- `js/interactions.js` — classificação conservadora e explicações didáticas.

## Evolução recomendada

1. Adicionar parser mmCIF e fallback automático para depósitos sem PDB legado.
2. Integrar RDKit.js para SMILES/SDF: descriptors, HBD/HBA, carga formal, grupos funcionais, geração 2D/3D e percepção de anéis/aromaticidade.
3. Detectar π–π/cátion–π com centroides/normais de anéis aromáticos e cargas explícitas.
4. Adicionar comparação de múltiplos ligantes e alinhamento por receptor.
5. Criar módulo SAR com séries definidas pelo usuário e tabela de substituições.
6. Importar Ki/Kd/IC50/EC50 somente de fontes rastreáveis (BindingDB, ChEMBL, IUPHAR/GtoPdb), sempre mostrando fonte, ensaio e unidade.
7. Exportar sessão de estudo (interações selecionadas, medidas e anotações) em JSON/PDF.

## Nota sobre afinidade

Não converta distância geométrica em afinidade. Ki, Kd, IC50 e EC50 têm significados experimentais diferentes e dependem do desenho do ensaio. O MVP deliberadamente não estima esses parâmetros.
