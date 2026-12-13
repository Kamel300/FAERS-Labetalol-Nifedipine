# Broad case finding. The baseline evidence rules still run independently.
make_expanded_rules <- function(normalize) {
  boundary <- function(pattern) paste0("(^| )(", pattern, ")( |$)")
  neonatal <- boundary(paste0("NEONAT(E|ES|AL|ALLY|OLOGY|OLOGIC|OLOGICAL)|",
    "INFAN(T|TS|TILE|CY)|NEW ?BORN(S)?|BAB(Y|IES)|PREEMIE(S)?|PRE ?TERM|",
    "PREMATUR(E|ITY)|LOW BIRTH ?WEIGHT|SMALL FOR GESTATIONAL AGE|",
    "LARGE FOR GESTATIONAL AGE|BIRTH WEIGHT|BIRTH ASPHYXIA|BIRTH TRAUMA|",
    "VERY LOW BIRTH ?WEIGHT|EXTREMELY LOW BIRTH ?WEIGHT|APGAR|",
    "HYPERBILIRUBIN(AEMIA|EMIA) NEONATAL|RETINOPATHY OF PREMATURITY|",
    "HYPOXIC ISCH(AE|E)MIC ENCEPHALOPATHY|NECROTI[ZS]ING ENTEROCOLITIS|",
    "MECONIUM ASPIRATION( SYNDROME)?|BRONCHOPULMONARY DYSPLASIA|",
    "PERSISTENT PULMONARY HYPERTENSION OF (THE )?NEW ?BORN"))
  nicu <- boundary(paste0("NICU|N I C U|NEONATAL (INTENSIVE|CRITICAL|SPECIAL) CARE|",
    "(NEW ?BORN|INFANT) (INTENSIVE|CRITICAL|SPECIAL) CARE|",
    "NEONATAL UNIT|SPECIAL CARE BABY UNIT|SCBU"))
  perinatal <- boundary(paste0("FET(U(S|SES)|AL)|FOET(U(S|SES)|AL)|",
    "IN UTERO|INTRA ?UTERINE|TRANS ?PLACENTAL|TRANS ?PLACENTALLY|",
    "PRE ?NATAL|PERI ?NATAL|POST ?NATAL|CONGENITAL|BIRTH DEFECT(S)?|",
    "PREGNAN(CY|CIES|T)|GESTATION(AL)?|TRIMESTER|MATERNAL|OBSTETRIC|",
    "ANTE ?NATAL|ANTE ?PARTUM|PERI ?PARTUM|POST ?PARTUM|GRAVIDARUM|",
    "PRE ?ECLAMPSIA|ECLAMPSIA|HELLP|TOCOLYSIS|MISCARRIAGE|",
    "STILL ?BIRTH|LIVE BIRTH|ECTOPIC|CESAREAN|CAESAREAN|",
    "AMNIOTIC|PLACENTAL|PLACENTA|LABOU?R (INDUCTION|PREMATURE)"))
  lactation <- boundary(paste0("BREAST ?MILK|HUMAN MILK|BREAST ?FEED(ING)?|BREASTFED|",
    "TRANS ?MAMMARY|LACTATION|LACTATING|NURSING (INFANT|BABY|MOTHER)"))
  exclusion_tocolysis <- boundary("TOCOLYSIS|TOCOLYTI(C|CS)|TOCO ?LYSIS")
  exclusion_preterm <- boundary(paste0("PRE ?TERM|PREMATURITY|PREMATURE (DELIVERY|BIRTH|BABY|INFANT|LABOU?R)|",
    "(DELIVERY|BIRTH|LABOU?R|INFANT|BABY) PREMATURE|THREATENED LABOU?R"))

  # Only repair whole words, and only when one anchor can explain a token.
  anchors <- c("NEONATE","NEONATES","NEONATAL","NEWBORN","NEWBORNS","INFANT","INFANTS",
    "INFANTILE","PREGNANCY","PREGNANT","PREGNANCIES","GESTATIONAL","PRENATAL",
    "PERINATAL","POSTNATAL","TRANSPLACENTAL","TRANSMAMMARY","BREASTMILK",
    "BREASTFEEDING","LACTATION","PRETERM","PREMATURE","PREMATURITY",
    "TOCOLYSIS","TOCOLYTIC","CONGENITAL","ECLAMPSIA","PREECLAMPSIA")
  families <- anchors
  families[grepl("^NEONAT",families)] <- "NEONATAL"
  families[grepl("^INFANT",families)] <- "INFANT"
  families[grepl("^NEWBORN",families)] <- "NEWBORN"
  transposed <- lapply(anchors, function(anchor) {
    letters <- strsplit(anchor, "", fixed=TRUE)[[1L]]
    vapply(seq_len(length(letters)-1L), function(i) {
      swapped <- letters
      swapped[c(i,i+1L)] <- letters[c(i+1L,i)]
      paste(swapped,collapse="")
    }, "")
  })
  cache <- new.env(hash=TRUE,parent=emptyenv())
  repair_words <- function(words) {
    tokens <- unique(unlist(words,use.names=FALSE))
    pending <- tokens[!tokens %chin% ls(cache,all.names=TRUE)]
    pending <- pending[grepl("^[A-Z]{5,15}$", pending) & !pending %chin% anchors]
    if (length(pending)) {
      distances <- adist(pending, anchors)
      for (j in seq_along(anchors)) {
        distances[pending %chin% transposed[[j]],j] <- 1L
      }
      near <- distances == 1L
      for (i in seq_along(pending)) {
        hits <- which(near[i,])
        family <- unique(families[hits])
        replacement <- if (length(hits)==1L) anchors[hits] else if (length(family)==1L) family else pending[i]
        assign(pending[i], replacement, envir=cache)
      }
    }
    repairs <- unlist(mget(tokens[nzchar(tokens)], cache, ifnotfound=NA_character_),
      use.names=TRUE)
    lapply(words,function(w) {
      replacement <- unname(repairs[w])
      w[!is.na(replacement)] <- replacement[!is.na(replacement)]
      paste(w,collapse=" ")
    })
  }

  function(field, values) {
    d <- data.table(term=unique(values))
    d <- d[!is.na(term) & nzchar(term)]
    d[, clean:=normalize(term)]
    if (!nrow(d)) return(d[,.(term,evidence=character())])
    labels <- c("expanded_neonatal_infant","expanded_intensive_care",
      "expanded_pregnancy_perinatal","expanded_lactation")
    patterns <- c(neonatal,nicu,perinatal,lactation)
    if (field=="INDI") {
      labels <- c(labels,"expanded_exclude_tocolysis","expanded_exclude_preterm")
      patterns <- c(patterns,exclusion_tocolysis,exclusion_preterm)
    }
    adjusted <- unlist(repair_words(strsplit(d$clean," ",fixed=TRUE)),use.names=FALSE)
    adjusted <- gsub("\\bNCIU\\b","NICU",adjusted,perl=TRUE)
    rbindlist(lapply(seq_along(labels),function(i) {
      direct <- grepl(patterns[i],d$clean,perl=TRUE)
      near <- !direct & d$clean!=adjusted & grepl(patterns[i],adjusted,perl=TRUE)
      data.table(term=d$term[direct|near],
        evidence=ifelse(direct[direct|near],labels[i],paste0(labels[i],"_spelling")))
    }))
  }
}
