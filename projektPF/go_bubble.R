# ==============================================================================
# PRZYGOTOWANIE WŁAŚCIWYCH NAZW KOLUMN DLA FUNKCJI GOBUBBLE
# ==============================================================================

# 1. Wycinamy z przefiltrowanej tabeli 'circ_dw' niezbędne kolumny wraz z oryginalną kategorią
circ_dw2 <- circ_dw[, c("category", "term", "adj_pval", "zscore", "count")]
circ_dw2 <- unique(circ_dw2)

# 2. Wymuszamy typ liczbowy dla wszystkich kolumn matematycznych
circ_dw2$count      <- as.numeric(circ_dw2$count)
circ_dw2$zscore     <- as.numeric(circ_dw2$zscore)
circ_dw2$adj_pval   <- as.numeric(circ_dw2$adj_pval) # <-- To naprawia błąd log()!

# 3. Klonujemy kolumny, aby system GOplot znalazł je niezależnie od wersji pakietu
circ_dw2$pvalue     <- circ_dw2$adj_pval
circ_dw2$enrichment <- circ_dw2$zscore

# Usuwamy ewentualne wiersze z błędami danych NA, które mogły powstać przy konwersji
circ_dw2 <- circ_dw2[!is.na(circ_dw2$adj_pval), ]

# ==============================================================================
# GENEROWANIE I ZAPIS IDEALNIE CZYSTEGO WYKRESU BĄBELKOWEGO
# ==============================================================================

tiff("GO_Bubble_Czysty.tiff", width = 300, height = 230, units = 'mm', res = 600, compression = "lzw")

# labels = Inf ukrywa surowe napisy z funkcji GOBubble (brak nakładania się).
# table.legend = FALSE usuwa wielką, brzydką tabelę z prawej strony.
GOBubble(circ_dw2, labels = Inf, table.legend = FALSE, ID = FALSE, display = "single")

dev.off()
