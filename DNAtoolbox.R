makeblastdb <- function(file, dbtype = "nucl", args = "") {
  system(paste(
    .findExecutable("makeblastdb"),
    "-in",
    file,
    "-dbtype",
    dbtype,
    args
  ))
}

.findExecutable <- function(exe, interactive = TRUE) {
  path <- Sys.which(exe)
  if (all(path == "")) {
    if (interactive)
      stop(
        "Executable for ",
        paste(exe, collapse = " or "),
        " not found! Please make sure that the software is correctly installed and, if necessary, path variables are set.",
        call. = FALSE
      )
    return(character(0))
  }
  
  path[which(path != "")[1]]
}



blastR <- function(blastn = "/opt/homebrew/bin/blastn",
                   db = "intI1",
                   query = "Query_raw1.fas",
                   outfmt = 6,
                   threads = 6,
                   identity = 50,
                   output = "file.txt"){
  
  blast_out <- system2(command = blastn, 
                       args = c("-db", db, 
                                "-query", query, 
                                "-outfmt", outfmt,
                                "-num_threads", threads,
                                "-perc_identity", identity,
                                "-out", output))
  
  
}


seq_tbl <- function (path, description = "^>", comment = "^;")
{
    fasta_file <- readLines(path)
    fasta_file <- stringr::str_trim(fasta_file)
    if (any(grepl(comment, fasta_file))) {
        fasta_file <- fasta_file[-grep(comment, fasta_file)]
    }
    description_lines <- grep(description, fasta_file)
    sections <- list()
    fencepost_lines <- c(description_lines, length(fasta_file) +
        1)
    for (i in 1:(length(fencepost_lines) - 1)) {
        sections[[i]] <- seq(fencepost_lines[i] + 1, fencepost_lines[i +
            1] - 1)
    }
    bio_seq <- lapply(sections, function(x, file = fasta_file) {
        stringr::str_c(file[x], collapse = "")
    })
    bio_seq <- unlist(bio_seq)
    data.frame(Description = sub(description, "", fasta_file[description_lines]),
        Sequence = bio_seq)
}


as.fasta <- function (x)
{
    if (inherits(x, "phy")) {
        result <- ConvFas(x, type = "phy")
    }
    else {
        if (inherits(x, "nxs")) {
            result <- ConvFas(x, type = "nxs")
        }
        else {
            if (any(regexpr(">", x[seq(1, length(x), by = 2)]) <
                0)) {
                xx <- 2 * which(regexpr(">", x[seq(1, length(x),
                  by = 2)]) < 0)
                if (length(xx) > 10) {
                  xx <- xx[1:10]
                }
                stop(paste("asfasta could not find \">\" in line: \n",
                  paste(xx, collapse = ", "), "... \n", "and can not convert",
                  x, " to fasta format\n"))
            }
            result <- ConvFas(x, "fas")
        }
    }
    return(result)
}


abspres <- function(data, sites.col, sp.col, keep.n = FALSE) {
  stopifnot(
    length(sites.col) == 1,
    length(sp.col) == 1,
    sites.col != sp.col,
    sites.col %in% 1 : ncol(data) | sites.col %in% names(data),
    sp.col %in% 1 : ncol(data) | sp.col %in% names(data),
    is.logical(keep.n)
  )
  presabs <- table(data[ ,c(sites.col, sp.col)])
  presabs <- as.data.frame(unclass(presabs))
  if (!keep.n)  presabs[presabs > 1] <- 1
  presabs <- data.frame(row.names(presabs), presabs)
  names(presabs)[1] <- names(subset(data, select = sites.col))
  rownames(presabs) <- NULL
  return(presabs)
} 


dataframe2fas <- function (x, file = NULL)
{
    if (is.null(file)) {
        "File name to save the results have to be given."
    }
    if (!is.data.frame(x)) {
        x <- as.data.frame(x)
    }
    if (ncol(x) == 1) {
        x <- cbind(rownames(x), x)
        colnames(x) <- c("Seqnames", "squence")
    }
    if (!ncol(x) == 2) {
        stop("Wrong dimention: the input dataframe must be \n either in 1 or 2 dimentions.")
    }
    dnanames <- as.character(x[, 1])
    dnas <- as.character(x[, 2])
    result <- c()
    for (i in 1:length(dnanames)) {
        result1 <- dnanames[i]
        result1 <- paste(">", result1, sep = "")
        result2 <- dnas[i]
        if (i == 1) {
            result <- c(result1, result2)
        }
        if (i > 1) {
            result <- c(result, result1, result2)
        }
    }
    if (!is.null(file)) {
        writeLines(result, file)
    }
    result <- as.fasta(result)
    return(result)
}


ConvFas <- function (fil = NULL, type = c("fas", "nxs", "phy")) 
{
    match.arg(type)
    dna = fil
    if (type == "fas") {
        seqNamPos = grep("^>", dna)
        pos = c(seqNamPos, length(dna) + 1)
        seqNam = dna[seqNamPos]
    }
    if (type == "nxs") {
        dna = dna[(grep("matrix", dna, ignore.case = TRUE) + 
            1):length(dna)]
        dna = dna[-which(dna == "" | dna == "end;" | dna == ";")]
        seqNam = unique(substr(dna, 1, regexpr(" ", dna) - 1))
    }
    if (type == "phy") {
        dna = dna[regexpr("[ATGC-]", dna) > 0]
        seqNam = substr(dna, 1, regexpr(" ", dna) - 1)
        seqNam = seqNam[-which(seqNam == "")]
    }
    nSeq = length(seqNam)
    for (i in 1:nSeq) {
        if (type == "fas") {
            st = pos[i] + 1
            ed = pos[i + 1] - 1
            stri = gsub(" ", "", paste(dna[st:ed], collapse = ""))
        }
        if (type == "nxs" | type == "phy") {
            nBlock = length(dna)/length(seqNam)
            rNam = ((1:nBlock) - 1) * nSeq + i
            stri = gsub("[ -]", "", gsub(seqNam[i], "", paste(dna[rNam], 
                collapse = "")))
            stri = toupper(stri)
        }
        Nam = paste(">", seqNam[i], sep = "")
        if (i == 1) {
            DNA = c(Nam, stri)
        }
        if (i > 1) {
            DNA = c(DNA, Nam, stri)
        }
    }
    DNA = gsub(">>", ">", DNA)
    class(DNA) <- "fasta"
    return(DNA)
}


"%likec%" <- function (x, pattern) {grepl(pattern, x, ignore.case=TRUE)}

"%like%" <- function (x, pattern) {grepl(pattern, x, ignore.case=TRUE, fixed = TRUE)}

"%unlike%" <- Negate("%likec%")

"%ni%" <- Negate("%in%")

Modes <- function(x) {
  ux <- unique(x)
  tab <- tabulate(match(x, ux))
  ux[tab == max(tab)]
}

check.beta.category <- function(pair, categories) {
  stations <- unlist(strsplit(pair, "-"))
  cat1 <- categories$Category[categories$Station == stations[1]]
  cat2 <- categories$Category[categories$Station == stations[2]]
  return(ifelse(cat1 == cat2, "Same", "Different"))
}



haplotype.table <- function(data,
                            label.col = "Label",
                            sequence.col = "Sequence",
                            print.dna = F,
                            fasta.name = "sequences.fas") {
  
  data.unique <- data[which(!duplicated(data[[sequence.col]])),]
  
  if (print.dna == T) {
      
          dataframe2fas(data.unique[c(label.col, sequence.col)], file = fasta.name)
  }
  
  haplo.list <- data %>%
    group_by(.data[[sequence.col]]) %>%
    summarise(duplicated_terminals = paste(.data[[label.col]], collapse = "|"),
              n.haplotypes = n(),
              label = strsplit(duplicated_terminals, "\\|")[[1]][1])
  
  return(haplo.list)
}

indels <- function(seq) {
  gaps <- gregexpr("-+", seq)[[1]]
  if (gaps[1] == -1) return(FALSE)  # no gaps = no frame break
  gap_lengths <- attr(gaps, "match.length")
  any(gap_lengths %% 3 != 0)
}


check_indels <- function(df, name_col = "name", seq_col = "sequence") {
  # Internal function to check internal gaps that break the frame
  has_frame_break <- function(seq) {
    # Remove leading and trailing gaps
    seq_trimmed <- sub("^-+", "", seq)        # remove leading dashes
    seq_trimmed <- sub("-+$", "", seq_trimmed)  # remove trailing dashes
    
    # Find internal gap regions
    gaps <- gregexpr("-+", seq_trimmed)[[1]]
    if (gaps[1] == -1) return(FALSE)  # no internal gaps
    
    gap_lengths <- attr(gaps, "match.length")
    any(gap_lengths %% 3 != 0)  # return TRUE if any gap length is not a multiple of 3
  }
  
  # Apply the internal function to each sequence
  df$indels <- sapply(df[[seq_col]], has_frame_break)
  
  # Message depending on results
  n_bad <- sum(df$indels)
  if (n_bad > 0) {
    message("Your file contains ", n_bad, " sequence(s) with internal indels that break the reading frame.")
  } else {
    message("Your file does not contain internal indels that break the reading frame.")
  }
  
  return(df)
}



replace_tail_gaps_with_N <- function(seqs, name_col = "Description", seq_col = "Sequence") {
  
  # Function to replace leading and trailing gaps with 'N's
  replace_tail_gaps <- function(seq) {
    # Convert to character in case it's a factor
    seq <- as.character(seq)
    
    # Count leading dashes
    lead_dashes <- regexpr("[^-]", seq) - 1
    if (lead_dashes > 0) {
      seq <- paste0(paste(rep("N", lead_dashes), collapse = ""), substring(seq, lead_dashes + 1))
    }
    
    # Count trailing dashes
    rev_seq <- rev(strsplit(seq, "")[[1]])
    trail_dashes <- regexpr("[^-]", paste(rev_seq, collapse = "")) - 1
    if (trail_dashes > 0) {
      seq <- paste0(substr(seq, 1, nchar(seq) - trail_dashes), paste(rep("N", trail_dashes), collapse = ""))
    }
    
    return(seq)
  }
  
  # Ensure sequence column is character
  seqs[[seq_col]] <- as.character(seqs[[seq_col]])
  
  # Apply function to all sequences
  seqs[[seq_col]] <- vapply(seqs[[seq_col]], replace_tail_gaps, character(1))
  
  return(seqs)
}
