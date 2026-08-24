# Datasets

The GitHub-ready tree keeps only `datasets/test1` so the project can be cloned, built, and smoke-tested without large files.

To run larger experiments, place each dataset under:

```text
datasets/<dataname>/vertex.txt
datasets/<dataname>/edge.txt
```

Optional source metadata files such as `README.<dataname>`, `meta.<dataname>`, and `out.<dataname>` can live in the same directory, but the executable only requires `vertex.txt` and `edge.txt`.

## Vertex File

Each line assigns a node to one side of the bipartite graph:

```text
<node_id> <side>
```

`side = 0` means U-side, and `side = 1` means L-side.

## Edge File

The loader reads two header pairs, then reads edges:

```text
<ignored> <ignored>
<number_of_nodes> <number_of_edges>
<u> <v>
...
```

The second pair is used to construct the graph. Each following line is an undirected bipartite edge between the two endpoint ids.

## Ignored by Git

The `.gitignore` excludes large dataset directories by default:

```text
datasets/*
!datasets/test1/
!datasets/test1/**
```

If a small benchmark should be committed later, add an explicit allow rule for that dataset.
