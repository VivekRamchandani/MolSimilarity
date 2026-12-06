from . import utils

import argparse
from pathlib import Path

import sqlite3
import faiss
import json

def handle_createdb(args: argparse.Namespace) -> None:
    """Handler for 'createdb' subcommand."""
    db_path: Path = args.dbPath
    data_file: Path = args.file

    if db_path.exists():
        raise FileExistsError("Folder already exists.")

    if not data_file.exists():
        raise FileNotFoundError("File not found !!")

    db_path.mkdir()

    suffix = data_file.suffix

    match suffix:
        case ".smi" | ".smiles":
            df = utils.load_smi(str(data_file))
            embeddings = utils.embed_smiles(df)
            utils.faiss_index_from_smiles(embeddings, db_path)
        case ".sdf":
            # TODO: process sdf and create faiss index
            pass
        case _:
            db_path.rmdir()
            raise Exception(f"File format {suffix} not supported !!!!!")

    conn = sqlite3.connect(db_path / "metadata.db")
    df.to_sql(name="metadata", con=conn)
    conn.close()

def handle_querydb(args: argparse.Namespace) -> None:
    """Handler for 'querydb' subcommand."""
    db_path: Path = args.dbPath
    query_file: Path = args.file

    # TODO: Check error for index and db exists !!
    conn = sqlite3.connect(str(db_path / "metadata.db"))
    cur = conn.cursor()

    index = faiss.read_index(str(db_path / "index"))

    # load query embeddings
    query_df = utils.load_smi(str(query_file))
    embeddings = utils.embed_smiles(query_df)

    results = []

    for i, embedding in enumerate(embeddings):
        query_result = {
            "query_id": str(query_df.iloc[i, 0]), 
        }

        distance, idx = utils.query_faiss_index(index, embedding, k=10)
        row_ids = idx + 1
        ids_str = f'{row_ids.tolist()}'.strip("[]")

        # Get Ids from from metadata db

        result = cur.execute(f'SELECT id FROM metadata WHERE ROWID IN ({ids_str})')
        rows = result.fetchall()

        query_result["records"] = [ 
            {"id": rows[i][0], "distance": float(distance[i])} for i in range(len(rows)) 
        ]
        results.append(query_result)

    with open('./query_result.json', 'w') as json_f:
        json.dump(results, json_f, indent=4)
    conn.close()


def build_parser() -> argparse.ArgumentParser:
    """Build argparser"""
    parser = argparse.ArgumentParser(
        prog="molSim",
        description="CLI tool for the molSim",
    )
    
    subparsers = parser.add_subparsers(
        dest="command",
        title="subcommands",
        description="Valid subcommands (use `molSim <command> --help` for more info)",
        required=True,
    )

    # Command: createdb
    parser_createdb = subparsers.add_parser(
        "createdb",
        help="Create a new database from a data file.",
        description="Creates a new database. Requires a folder path and a data file.",
    )
    parser_createdb.add_argument(
        "--dbPath",
        required=True,
        type=Path,
        help="Path to new database folder (e.g., /path/to/db)",
    )
    parser_createdb.add_argument(
        "--file",
        required=True,
        type=Path,
        help="Path to a molecule file (e.g., data.smi)",
    )
    parser_createdb.set_defaults(func=handle_createdb)

    # Command: querydb
    parser_querydb = subparsers.add_parser(
        "querydb",
        help="Run queries on an existing database.",
        description="Querying the database for similar molecules. Requires a DB folder path and a query file.",
    )
    parser_querydb.add_argument(
        "--dbPath",
        required=True,
        type=Path,
        help="Path to existing database folder (e.g., /path/to/db)",
    )
    parser_querydb.add_argument(
        "--file",
        required=True,
        type=Path,
        help="Path to a molecule file (e.g., query.smi)",
    )
    parser_querydb.set_defaults(func=handle_querydb)

    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    # Route execution to handler function
    args.func(args)


if __name__ == "__main__":
    main()