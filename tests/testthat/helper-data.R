toy_features <- paste0("glycoform_", 1:4)
toy_samples <- paste0("s", 1:4)

toy_diffexp <- data.frame(adj.P.Val = c(0.01, 0.30, 0.04, 0.90),
                          logFC = c(2, 0.5, -1.5, 0.1),
                          protein = c("P1", "P1", "P2", "P2"),
                          gene = c("A", "A", "B", "B"),
                          protein_site = c(10, 10, 20, 30),
                          GlycanList = c("HexNAc(2)Hex(1)", "HexNAc(2)Hex(2)", "HexNAc(3)Hex(3)", "HexNAc(1)"),
                          row.names = toy_features)

toy_matrix <- matrix(as.numeric(1:16), nrow = 4,
                     dimnames = list(toy_features, toy_samples))

toy_sample_metadata <- data.frame(group = c("a", "a", "b", "b"),
                                  sample = toy_samples,
                                  row.names = toy_samples)

toy_feature_metadata <- data.frame(protein = c("P1", "P1", "P2", "P2"),
                                   gene = c("A", "A", "B", "B"),
                                   ID = paste0("site_", 1:4),
                                   row.names = toy_features)
