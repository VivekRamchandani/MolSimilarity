import pandas as pd
import numpy as np

from rdkit import Chem
from . import proximity_graph_creator, graph_creator, embed_graph
import faiss

from contextlib import contextmanager
import os

@contextmanager
def __silencio__():
    """Silence !!"""
    # Open the null device
    null_fd = os.open(os.devnull, os.O_RDWR)
    # Save a copy of the original stdout file descriptor (usually 1)
    save_fd = os.dup(1)
    try:
        # Overwrite file descriptor 1 with the null device
        os.dup2(null_fd, 1)
        yield
    finally:
        # Restore original stdout file descriptor
        os.dup2(save_fd, 1)
        # Clean up open descriptors
        os.close(null_fd)
        os.close(save_fd)

def load_smi(file: str) -> pd.DataFrame:
    """Read .smi file format and laod smiles into dataframe

    Args:
        file (str): filepath
    """
    df = pd.read_csv(file, sep=r"\s+", names=["smiles", "id"])
    df = df.dropna()

    if not df.shape[0]:
        raise Exception("Empty file !??")

    df = df.reindex(["id", "smiles"], axis="columns")
    return df

def load_sdf(file: str) -> Chem.SDMolSupplier:
    """Returns rdkit's molecule reader from .sdf file

    Args:
        file (str): filepath
    """
    pass

def embed_smiles(df: pd.DataFrame) -> np.ndarray:
    """Embed Smiles
    
    Args:
        df (pd.DataFrame): DataFame containing smiles inside column `smiles`.

    Returns:
        embeddings (np.ndarray): Embeddings for smiles
    """

    creator = proximity_graph_creator(distance=2.25)

    rows = len(df)

    df["embeddings"] = None
    total_failed = 0

    for i in range(0, rows, 10000):
        end = min(i + 10000, rows)
        # graphs = np.empty(end - i, dtype=object)
        
        # Suppressing logging of fglt
        with __silencio__():
            for idx in range(i, end):
                graph = creator.createFromSmiles(df.loc[idx, "smiles"])

                # Failed creating 
                if graph == None:
                    total_failed += 1
                    continue

                df.at[idx, "embeddings"] = embed_graph(graph)

        print(f"Processed {end}/{rows}")

    print(f"Total Failed: {total_failed}")

    df.dropna(inplace=True, ignore_index=True)

    x = np.stack(df["embeddings"].to_numpy())

    return x

def faiss_index_from_smiles(x: np.ndarray, path: str):
    """Creates faiss index from smiles and writes at given path
    
    Args:
        x (np.ndarray): Embeddings
        path (str): folder path to store faiss index
    """

    # Index config
    dim = x.shape[1]    # vector dimension 105
    m = 7               # 7 subvectors (each subvector dimension 15)
    nbits = 6           # 64 centroid for each subspace
    nlist = 512         # Max centroid we need 448 (7 x 64) 

    quantizer = faiss.IndexFlatL2(dim)
    index = faiss.IndexIVFPQ(quantizer, dim, nlist, m, nbits)

    index.train(x)
    if not index.is_trained:
        raise Exception("What the helllll !!!!")
    index.add(x)

    # Configuring Index
    index.nprobe = 10

    faiss.write_index(index, str(path / "index"))

def query_faiss_index(index, embedding: np.ndarray, k: int) -> tuple:
    """querys faiss index and returns index of top `k` match 
    with their distance.

    Args:
        index: faiss index
        embedding (np.ndarray): Embedding to query
        k (int): Number of nearest neighbors to return
    
    Returns:
        result (tuple): Returns ([index], [distance])  
    """

    d = embedding.shape[0]
    if d != index.d:
        raise Exception("Embedding size mismatch !!")

    xq = np.array([embedding])
    distance, idx = index.search(xq, k)

    print(len(distance[0]), len(idx[0]))
    return distance[0], idx[0]