# molSim

Molecular Structure Similarity Search

Find molecules with similar structures using graph-based features and embeddings.
`molSim` converts SMILES strings into molecular graphs, embeds them into fixed-length
vectors, and indexes them with FAISS — all usable from the command line.

![Similar molecular graphs](images/similar.png)

## Features

- **Graph creation** from SMILES — normal (bond) graphs or 3D proximity graphs
- **Graph embeddings** via graphlet degree vectors and graphlet correlation matrices (105-dimensional)
- **FAISS-powered similarity database** built from a `.smi`/`.smiles` file
- **Command-line interface** to create and query molecule databases
- **Normalized embeddings** for faster similarity computation

## Installation

```bash
# Clone the repository
git clone <repository-url>
cd molecule-similarity

# Create and activate a virtual environment
python -m venv .venv
source .venv/bin/activate        # Linux/macOS
# .venv\Scripts\activate         # Windows

# Install dependencies
pip install rdkit networkx numpy pandas faiss-cpu pyfglt
```

> `molSim` is distributed as a package and is invoked as a module:
> `python -m molSim <command> [options]`

## Quick Start — CLI

### 1. Prepare a molecule file

`molSim` reads a whitespace-separated `.smi` (or `.smiles`) file with two columns —
`SMILES` and an identifier — and no header row:

```text
C1(Br)C=CC(C=O)=CC=1Br  ID-29035065
N(=O)(=O)C1C=C(Br)C=CC=1C=O  ID-60571378
N1C2C=CC=CC=2CCC(Br)C1=O  ID-37750731
N1C2C=CC(=CC=2C(CCO)=C1)Br ID-13738914
```

### 2. Create the similarity database

Build a FAISS index from your molecule file:

```bash
python -m molSim createdb \
  --dbPath ./myDB \
  --file data/data.smi
```

This command:

1. Reads the SMILES file
2. Converts each molecule into a proximity graph
3. Computes a normalized 105-dimensional embedding per molecule
4. Trains and writes a FAISS `IndexIVFPQ` index to `./myDB/index`
5. Stores the metadata (SMILES, ID) in `./myDB/metadata.db`

### 3. Query the database

Run a similarity search against an existing database:

```bash
python -m molSim querydb \
  --dbPath ./myDB \
  --file queries/query.smi
```

Get help for any subcommand:

```bash
python -m molSim --help
python -m molSim createdb --help
python -m molSim querydb --help
```

## CLI Reference

### `molSim createdb`

Create a new similarity database from a molecule file.

```bash
python -m molSim createdb --dbPath PATH --file FILE
```

| Argument     | Required | Description                                           |
|--------------|----------|-------------------------------------------------------|
| `--dbPath`   | Yes      | Path to the new database folder to create             |
| `--file`     | Yes      | Path to a `.smi`/`.smiles` molecule file              |

### `molSim querydb`

Query an existing database for structurally similar molecules.

```bash
python -m molSim querydb --dbPath PATH --file FILE
```

| Argument     | Required | Description                                           |
|--------------|----------|-------------------------------------------------------|
| `--dbPath`   | Yes      | Path to an existing database folder                   |
| `--file`     | Yes      | Path to a query molecule file (`.smi`/`.smiles`)      |

> The `querydb` subcommand is currently a work in progress. See the [Roadmap](#roadmap).

## Python API

For finer control, `molSim` can also be used directly as a library:

```python
from molSim import graph_creator, proximity_graph_creator, embed_graph

# 1. Create a proximity graph from a SMILES string
creator = proximity_graph_creator(distance=2.1)
graph = creator.createFromSmiles("N1C2C=CC=CC=2CCC(Br)C1=O")

# 2. Embed the graph (normalized for faster similarity)
embedding = embed_graph(graph, normalize=True)
# array([ 0.1687,  0.2010,  0.1090, ...], dtype=float32)  # shape: (105,)
```

### Available creators

| Function                      | Description                                |
|-------------------------------|--------------------------------------------|
| `graph_creator()`             | Normal bond-based graph from a molecule    |
| `proximity_graph_creator(d)`  | 3D proximity graph with distance cutoff `d`|

### GraphCreator methods

| Method                        | Description                                |
|-------------------------------|--------------------------------------------|
| `createFromSmiles(smiles)`    | Build a graph from a SMILES string         |
| `createUsingMolecule(mol)`    | Build a graph from an RDKit `Mol` object   |
| `createFromSDF(supplier)`     | Build a graph from an SDF molecule supplier|

## Project Structure

```
molecule-similarity/
├── README.md
├── molSim/                 # Library source
│   ├── __main__.py         # CLI entry point (python -m molSim)
│   ├── __init__.py         # Public API
│   ├── graphs.py           # Graph creation & graphlet embeddings
│   └── utils.py            # File loading & FAISS indexing
├── images/
│   ├── similar.png         # Example similar-molecule visualization
│   └── proximity_graph.png # Example proximity graph
└── tests/                  # Unit tests
```

## Roadmap

- [x] Graph creation from SMILES (normal & proximity)
- [x] Graphlet-based molecular embeddings
- [x] FAISS database CLI (`molSim createdb`)
- [ ] Similarity search CLI (`molSim querydb`)
- [ ] Weisfeiler–Leman algorithm for atom-level (node) features
- [ ] SDF format support for graph creation

## Contributing

Contributions are welcome! Please open an issue or pull request for bug fixes,
new features, or documentation improvements.

## License

MIT License