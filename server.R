server <- function(input, output, session) {
  
  # ==========================================================================
  # 01 | LOCAL INPUT HELPERS
  # ==========================================================================
  
  saved <- function(id, default) {
    isolate(input[[id]]) %||% default
  }
  
  read_number <- function(id, label, lower = 0, upper = Inf, default = NULL) {
    x <- input[[id]]
    if (is.null(x) && !is.null(default) && !id %in% names(input)) {
      x <- default
    }
    
    if (is.null(x) ||
        length(x) != 1L ||
        !is.finite(x) ||
        x < lower ||
        x > upper) {
      stop(paste("Enter a valid value for", label))
    }
    
    x
  }
  
  read_arm_count <- function() {
    n <- read_number(
      "n_arms",
      "number of initial arms",
      lower = 2
    )
    
    if (n != floor(n)) {
      stop("The number of initial arms must be an integer.")
    }
    
    n
  }
  
  safe_state <- function(expr) {
    tryCatch(
      list(
        ok = TRUE,
        value = force(expr)
      ),
      
      error = function(e) {
        list(
          ok = FALSE,
          message = conditionMessage(e)
        )
      }
    )
  }
  
  
  # ==========================================================================
  # 02 | TRUTH: COMMITTED TREATMENT AND STAGE DEFINITIONS
  # ==========================================================================
  
  definitions <- reactiveVal(list(
    drugs = c("Drug", "SoC"),
    stages = c("Induction", "Maintenance")
  ))
  
  aml_enabled <- reactive(isTRUE(input$aml_enabled) && length(definitions()$stages) == 2L)
  response_enabled <- reactive(!aml_enabled() && isTRUE(input$response_enabled))

  aml_default_covariates <- list(
    age_ge_60 = list(label = "Age 60 or older", p = 109 / 271),
    ecog_ps_2 = list(label = "ECOG performance status 2", p = 36 / 270)
  )

  covariate_ids <- reactive({
    count <- input$aml_n_covariates %||% 0
    req(length(count) == 1L, is.finite(count), count >= 0, count <= 20, count == floor(count))
    keys <- names(aml_default_covariates)
    if (count <= length(keys)) return(head(keys, count))
    c(keys, paste0("x", seq.int(length(keys) + 1L, count)))
  })

  output$aml_covariate_controls <- renderUI({
    tagList(lapply(covariate_ids(), function(key) {
      preset <- aml_default_covariates[[key]]
      tagList(
        tags$h5(key),
        textInput(paste0("aml_label_", key), "Optional label", saved(paste0("aml_label_", key), preset$label %||% "")),
        selectInput(paste0("aml_dist_", key), "Distribution",
          c("Normal" = "normal", "Bernoulli" = "binary"),
          selected = saved(paste0("aml_dist_", key), if (is.null(preset)) "normal" else "binary")),
        conditionalPanel(sprintf("input.aml_dist_%s === 'normal'", key),
          numericInput(paste0("aml_mean_", key), "Mean", saved(paste0("aml_mean_", key), 0)),
          numericInput(paste0("aml_sd_", key), "SD", saved(paste0("aml_sd_", key), 1), min = 0.001)),
        conditionalPanel(sprintf("input.aml_dist_%s === 'binary'", key),
          numericInput(paste0("aml_cov_p_", key), "P(1)", saved(paste0("aml_cov_p_", key), preset$p %||% 0.5),
            min = 0, max = 1, step = 0.05))
      )
    }))
  })

  aml_choices <- function(model) {
    keys <- covariate_ids()
    labels <- vapply(keys, function(key) {
      label <- trimws(input[[paste0("aml_label_", key)]] %||% "")
      if (nzchar(label)) paste0(key, " (", label, ")") else key
    }, character(1))
    options <- c(Arm = "Arm", setNames(keys, labels))
    if (model %in% c("maintenance", "consolidation_os", "maintenance_os")) {
      options <- c(options, "HSCT pathway" = "HSCT")
    }
    options
  }

  aml_default_terms <- function() {
    intersect(names(aml_default_covariates), covariate_ids())
  }

  aml_terms <- function(model) {
    id <- paste0("aml_terms_", model)
    selected <- input[[id]]
    if (!id %in% names(input)) selected <- aml_default_terms()
    intersect(selected, unname(aml_choices(model)))
  }

  initial_treatment_default <- function(i, drugs) {
    if (aml_enabled()) drugs[min(i, length(drugs))] else
      drugs[if (i <= 2L) 1L else min(2L, length(drugs))]
  }

  aml_reference_arm <- function(n) {
    drugs <- definitions()$drugs
    treatments <- vapply(seq_len(n), function(i) {
      input[[paste0("arm_drug_", i)]] %||% initial_treatment_default(i, drugs)
    }, character(1))
    indices <- soc_indices(treatments)
    if (length(indices)) indices[1L] else 1L
  }

  aml_formula <- function(terms) {
    paste("~", if (length(terms)) paste(terms, collapse = " + ") else "1")
  }

  aml_specs <- aml_model_specs()
  aml_probability_source <- c(
    remission = "176 / 268 treated patients achieved CR/CRi by independent review.",
    consolidation = "164 / 176 independent-review responders started consolidation.",
    hsct = "89 / 175 consolidation entrants received allo-HCT during consolidation.",
    maintenance = "92 / 175 consolidation entrants started maintenance. This is a proxy for the probability among patients alive at the simulated maintenance gate."
  )
  for (row in seq_len(nrow(aml_specs))) local({
    spec <- aml_specs[row, ]
    key <- spec$id
    output[[paste0("aml_formula_", key)]] <- renderText({
      terms <- aml_terms(key)
      if (spec$binary) {
        p <- input[[paste0("aml_p_", key)]] %||% aml_soc_probability[[key]]
        return(paste(if (length(terms)) "Logistic" else "Fixed probability",
          "·", aml_formula(terms), "· Baseline", paste0(signif(100 * p, 4), "%")))
      }
      paste("Log hazard multiplier ·", aml_formula(terms))
    })
    output[[paste0("aml_parameters_", key)]] <- renderUI({
      terms <- aml_terms(key)
      n <- input$n_arms %||% 2
      req(is.finite(n), n >= 2, n == floor(n))
      ref <- if ("Arm" %in% terms) aml_reference_arm(n) else NULL
      coefficient <- function(term, label) {
        id <- paste("aml_beta", key, term, sep = "_")
        numericInput(id, label, saved(id, 0), step = 0.1)
      }
      tagList(
        lapply(terms, function(term) {
          if (term != "Arm") return(coefficient(term, term))
          lapply(setdiff(seq_len(n), ref), function(i) {
            coefficient(paste0("arm", i, "_ref", ref), paste("Arm", i, "vs. arm", ref))
          })
        })
      )
    })
  })

  output$aml_model_controls <- renderUI({
    if (!aml_enabled()) return(helpText("Use two assignment stages for the AML pathway."))
    tagList(lapply(seq_len(nrow(aml_specs)), function(row) {
      spec <- aml_specs[row, ]
      tagList(
        tags$details(
          tags$summary(spec$label, " · ", code(textOutput(paste0("aml_formula_", spec$id), inline = TRUE))),
          if (spec$id == "hsct") helpText("Yes includes HSCT only or chemo followed by HSCT. No is chemo only."),
          if (spec$id == "maintenance") helpText("Patients who enter maintenance receive their original treatment."),
          if (spec$binary) {
            id <- paste0("aml_p_", spec$id)
            tagList(
              numericInput(id, "Baseline P(Yes)", saved(id, aml_soc_probability[[spec$id]]),
                min = 0, max = 1, step = 0.01),
              helpText(aml_probability_source[[spec$id]])
            )
          },
          uiOutput(paste0("aml_picker_", spec$id)),
          uiOutput(paste0("aml_parameters_", spec$id))
        )
      )
    }))
  })

  for (id in aml_specs$id) local({
    key <- id
    output[[paste0("aml_picker_", key)]] <- renderUI({
      choices <- aml_choices(key)
      id <- paste0("aml_terms_", key)
      selectizeInput(id, "Predictors", choices,
        selected = isolate(aml_terms(key)), multiple = TRUE)
    })
  })

  aml_outputs <- c("aml_covariate_controls", "aml_model_controls",
    paste0("aml_parameters_", aml_specs$id), paste0("aml_picker_", aml_specs$id))
  for (id in aml_outputs) outputOptions(output, id, suspendWhenHidden = FALSE)

  read_aml <- function(n_arms) {
    keys <- covariate_ids()
    defs <- setNames(lapply(keys, function(key) {
      label <- trimws(input[[paste0("aml_label_", key)]] %||% "")
      dist <- input[[paste0("aml_dist_", key)]]
      if (is.null(dist)) stop("Waiting for baseline covariate settings.")
      if (dist == "normal") {
        list(label = label, distribution = dist,
          mean = read_number(paste0("aml_mean_", key), paste(key, "mean"), lower = -Inf),
          sd = read_number(paste0("aml_sd_", key), paste(key, "SD"), lower = 0.001))
      } else {
        list(label = label, distribution = dist,
          p = read_number(paste0("aml_cov_p_", key), paste(key, "probability"), upper = 1))
      }
    }), keys)
    ref <- aml_reference_arm(n_arms)
    models <- setNames(lapply(seq_len(nrow(aml_specs)), function(row) {
      spec <- aml_specs[row, ]
      key <- spec$id
      terms <- aml_terms(key)
      get_coefficient <- function(term) {
        read_number(paste("aml_beta", key, term, sep = "_"),
          paste(spec$label, term, "coefficient"), lower = -Inf, default = 0)
      }
      coefficients <- setNames(lapply(terms, function(term) {
        if (term != "Arm") return(get_coefficient(term))
        vapply(seq_len(n_arms), function(i) {
          if (i == ref) 0 else get_coefficient(paste0("arm", i, "_ref", ref))
        }, numeric(1))
      }), terms)
      p <- if (spec$binary) read_number(paste0("aml_p_", key),
        spec$label, upper = 1, default = aml_soc_probability[[key]]) else NULL
      list(
        binary = spec$binary, formula = aml_formula(terms),
        probability = if (!length(terms)) p else NULL,
        intercept = if (spec$binary && length(terms)) qlogis(p) else 0,
        coefficients = coefficients
      )
    }), aml_specs$id)
    list(covariates = defs, models = models)
  }

  observeEvent(input$apply_definitions, {
    result <- safe_state({
      drugs <- parse_names(input$drug_names)
      stages <- parse_names(input$stage_names)
      
      if (length(stages) > 2L) {
        stop("This version supports one or two stages.")
      }
      
      list(
        drugs = drugs,
        stages = stages
      )
    })
    
    if (result$ok) {
      definitions(result$value)
    } else {
      showNotification(
        result$message,
        type = "error"
      )
    }
  })
  
  
  # ==========================================================================
  # 03 | TRUTH: PARAMETER ROW DEFINITIONS
  # Independent of trial arms and allocation.
  # ==========================================================================
  
  parameter_rows <- reactive({
    defs <- definitions()
    
    first <- data.frame(
      stage = 1L,
      first = defs$drugs,
      current = defs$drugs,
      response = NA_integer_,
      stringsAsFactors = FALSE
    )
    
    first$id <- vapply(
      first$first,
      
      function(d) {
        parameter_id(1, d)
      },
      
      character(1)
    )
    
    if (aml_enabled()) first$id <- paste0("aml_weekly_", first$id)
    if (length(defs$stages) == 1L) {
      return(first)
    }
    
    second <- expand.grid(
      first = defs$drugs,
      current = defs$drugs,
      
      response = if (response_enabled()) {
        c(0L, 1L)
      } else {
        NA_integer_
      },
      
      stringsAsFactors = FALSE,
      KEEP.OUT.ATTRS = FALSE
    )
    
    if (aml_enabled()) second <- second[second$first == second$current, , drop = FALSE]
    second$stage <- 2L
    
    second$id <- vapply(
      seq_len(nrow(second)),
      
      function(i) {
        parameter_id(
          2,
          second$first[i],
          second$current[i],
          
          if (!is.na(second$response[i])) {
            second$response[i]
          } else {
            NULL
          }
        )
      },
      
      character(1)
    )
    
    if (aml_enabled()) second$id <- paste0("aml_weekly_", second$id)
    rbind(
      first,
      second[, names(first)]
    )
  })
  
  
  # ==========================================================================
  # 04 | TRUTH: RESPONSE CONTROLS
  # ==========================================================================
  
  output$response_controls <- renderUI({
    defs <- definitions()
    
    if (length(defs$stages) == 1L) {
      return(
        helpText(
          "Response after stage 1 requires a second stage."
        )
      )
    }
    
    if (!response_enabled()) {
      return(
        helpText(
          "Response is omitted from the current truth model."
        )
      )
    }
    
    tagList(
      helpText(
        "P(R=1), conditional on remaining eligible at assessment.",
        "Defined by initial treatment, regardless of trial arms."
      ),
      
      lapply(defs$drugs, function(d) {
        id <- paste0(
          "response_",
          drug_key(d)
        )
        
        numericInput(
          id,
          paste0(d, ": P(R=1)"),
          value = saved(id, 0.5),
          min = 0,
          max = 1,
          step = 0.05
        )
      })
    )
  })
  
  
  # ==========================================================================
  # 05 | TRUTH: SURVIVAL CONTROLS
  # Stage 1: initial treatment.
  # Stage 2: initial treatment x current treatment x response.
  # ==========================================================================
  
  soc_hazard <- aml_soc_hazard()
  default_os_hazard <- function(row) {
    if (!aml_enabled()) return(0.1)
    active <- tolower(row$first) %in% c("drug", "quizartinib")
    if (row$stage == 1L) {
      soc_hazard[["induction"]] * if (active) 0.80 else 1
    } else {
      soc_hazard[["maintenance"]] * if (active) 0.75 else 1
    }
  }

  output$hazard_controls <- renderUI({
    defs <- definitions()
    rows <- parameter_rows()
    
    tagList(
      lapply(seq_along(defs$stages), function(s) {
        stage_rows <- rows[
          rows$stage == s,
          ,
          drop = FALSE
        ]
        
        tags$details(
          open = if (s == 1L) NA else NULL,
          
          tags$summary(
            paste0(
              "Stage ", s, ": ",
              defs$stages[s]
            )
          ),
          
          br(),
          
          lapply(seq_len(nrow(stage_rows)), function(i) {
            row <- stage_rows[i, ]
            
            label <- if (s == 1L) {
              paste0(
                row$first,
                ": hazard"
              )
              
            } else {
              paste0(
                row$first,
                " → ",
                row$current,
                
                if (!is.na(row$response)) {
                  paste0(
                    " | R=",
                    row$response
                  )
                } else {
                  ""
                },
                
                ": hazard"
              )
            }
            
            numericInput(
              row$id,
              if (aml_enabled()) paste0(label, " per week") else label,
              value = saved(row$id, default_os_hazard(row)),
              min = 0,
              step = if (aml_enabled()) 0.0001 else 0.01
            )
          })
        )
      })
    )
  })
  
  
  # ==========================================================================
  # 06 | TRUTH: BUILD PARAMETER OBJECT
  # ==========================================================================
  
  truth_state <- reactive({
    safe_state({
      defs <- definitions()
      rows <- parameter_rows()
      
      rows$hazard <- vapply(seq_len(nrow(rows)), function(i) {
        row <- rows[i, ]
        label <- if (row$stage == 1L) row$first else paste(row$first, "→", row$current)
        if (!is.na(row$response)) label <- paste0(label, " (response ", row$response, ")")
        read_number(row$id, paste(label, defs$stages[row$stage], "hazard"),
          default = default_os_hazard(row))
      }, numeric(1))
      
      use_response <- length(defs$stages) == 2L &&
        response_enabled()
      
      response <- NULL
      
      if (use_response) {
        response <- data.frame(
          treatment = defs$drugs,
          
          probability = vapply(
            defs$drugs,
            
            function(d) {
              read_number(
                paste0(
                  "response_",
                  drug_key(d)
                ),
                
                paste(
                  d,
                  "response probability"
                ),
                
                lower = 0,
                upper = 1
              )
            },
            
            numeric(1)
          ),
          
          stringsAsFactors = FALSE
        )
      }
      
      # --------------------------------------------------------------------------
      # Read independent random-censoring parameters
      # --------------------------------------------------------------------------
      
      censor_distribution <- input$censor_distribution %||% "none"
      
      positive_number <- function(id, label) {
        x <- read_number(id, label)
        
        if (x <= 0) {
          stop(paste(label, "must be positive."))
        }
        
        x
      }
      
      censor_parameters <- switch(
        censor_distribution,
        
        none = list(),
        
        exponential = list(
          rate = positive_number(
            "censor_rate",
            "Exponential censoring rate"
          )
        ),
        
        weibull = list(
          shape = positive_number(
            "censor_shape",
            "Weibull censoring shape"
          ),
          
          scale = positive_number(
            "censor_scale",
            "Weibull censoring scale"
          )
        ),
        
        uniform = {
          lower <- read_number(
            "censor_min",
            "Uniform censoring minimum"
          )
          
          upper <- read_number(
            "censor_max",
            "Uniform censoring maximum"
          )
          
          if (upper <= lower) {
            stop("Uniform censoring maximum must exceed its minimum.")
          }
          
          list(
            min = lower,
            max = upper
          )
        },
        
        stop("Select a valid censoring distribution.")
      )
      
      censoring <- list(
        mechanism = "independent",
        distribution = censor_distribution,
        parameters = censor_parameters
      )
      
      list(
        drugs = defs$drugs,
        stages = defs$stages,
        distribution = "exponential_within_stage",
        response_enabled = use_response,
        response = response,
        survival = rows,
        censoring = censoring
      )
    })
  })
  
  
  # ==========================================================================
  # 07 | DESIGN: INITIAL-ARM CONTROLS
  # Any integer arm count >= 2.
  # ==========================================================================
  
  output$initial_controls <- renderUI({
    defs <- definitions()
    
    count <- safe_state(
      read_arm_count()
    )
    
    if (!count$ok) {
      return(
        helpText(count$message)
      )
    }
    
    n <- count$value
    
    previous_ratio <- saved(
      "initial_ratio",
      ""
    )
    
    ratio_valid <- safe_state(
      parse_ratio(previous_ratio, n)
    )
    
    ratio_value <- if (ratio_valid$ok) {
      previous_ratio
    } else {
      paste(
        rep(1, n),
        collapse = ":"
      )
    }
    
    tagList(
      lapply(seq_len(n), function(i) {
        name_id <- paste0(
          "arm_name_",
          i
        )
        
        drug_id <- paste0(
          "arm_drug_",
          i
        )
        
        default_treatment <- initial_treatment_default(i, defs$drugs)
        previous <- saved(drug_id, default_treatment)
        
        tagList(
          textInput(
            name_id,
            paste("Arm", i, "label"),
            saved(
              name_id,
              if (aml_enabled()) {
                if (i <= length(defs$drugs)) default_treatment else paste("Arm", i)
              } else if (i <= 3L && length(defs$drugs) >= 2L) {
                c(
                  paste(defs$drugs[1], defs$drugs[1], sep = " + "),
                  paste(defs$drugs[1], defs$drugs[2], sep = " + "),
                  paste(defs$drugs[2], defs$drugs[2], sep = " + ")
                )[i]
              } else {
                paste("Arm", i)
              }
            )
          ),
          
          selectInput(
            drug_id,
            paste("Arm", i, "initial treatment"),
            choices = defs$drugs,
            selected = intersect(
              previous,
              defs$drugs
            )
          )
        )
      }),
      
      textInput(
        "initial_ratio",
        "Initial allocation weights",
        value = ratio_value
      )
    )
  })
  
  
  # ==========================================================================
  # 08 | DESIGN: SECOND-STAGE CONTROLS
  # Every arm explicitly specifies its stage-2 treatment assignment.
  # No automatic continuation.
  # ==========================================================================
  
  output$stage2_controls <- renderUI({
    defs <- definitions()
    
    if (length(defs$stages) == 1L) {
      return(NULL)
    }
    
    if (aml_enabled()) return(helpText("Maintenance follows the original randomized treatment."))
    count <- safe_state(
      read_arm_count()
    )
    
    if (!count$ok) {
      return(NULL)
    }
    
    n <- count$value
    
    tagList(
      h4(
        paste0(
          "Stage 2: ",
          defs$stages[2]
        )
      ),
      
      helpText(
        "For each arm, manually assign a treatment or re-randomize.",
        "Specified treatment means no re-randomization."
      ),
      
      lapply(seq_len(n), function(i) {
        prefix <- paste0(
          "s",
          i,
          "_"
        )
        
        rules <- c(
          "Everyone reaching stage 2" = "all"
        )
        
        if (response_enabled()) {
          rules <- c(
            rules,
            "Based on response" = "response"
          )
        }
        
        previous <- saved(
          paste0(prefix, "rule"),
          "all"
        )
        
        if (!previous %in% unname(rules)) {
          previous <- "all"
        }
        
        tags$details(
          open = NA,
          
          tags$summary(
            paste(
              "Stage-2 assignment: arm",
              i
            )
          ),
          
          selectInput(
            paste0(prefix, "rule"),
            "Assignment branches",
            choices = rules,
            selected = previous
          ),
          
          conditionalPanel(
            sprintf(
              "input['%srule'] === 'all'",
              prefix
            ),
            
            branch_ui(
              paste0(prefix, "all_"),
              "All eligible patients",
              defs$drugs,
              saved
            )
          ),
          
          conditionalPanel(
            sprintf(
              "input['%srule'] === 'response'",
              prefix
            ),
            
            branch_ui(
              paste0(prefix, "r1_"),
              "Responders (R=1)",
              defs$drugs,
              saved
            ),
            
            branch_ui(
              paste0(prefix, "r0_"),
              "Nonresponders (R=0)",
              defs$drugs,
              saved
            )
          )
        )
      })
    )
  })
  
  
  # ==========================================================================
  # 09 | DESIGN: STAGE TIMING
  # ==========================================================================
  
  continuation_controls <- function(gate) {
    defs <- definitions()
    if (length(defs$stages) != 2L) return(helpText("Requires a two-stage design."))
    tagList(
      checkboxInput(paste0("gate", gate, "_enabled"), "Enable this continuation decision",
                    saved(paste0("gate", gate, "_enabled"), FALSE)),
      if (gate == 1L) numericInput("consolidation_time", "Consolidation start / decision time (t)",
                                  saved("consolidation_time", 0.5), min = 0.001, step = 0.1),
      textInput(paste0("gate", gate, "_continue"), "Continue when",
                saved(paste0("gate", gate, "_continue"), if (gate == 1L) "CR / CRi and continuing" else "Blood count recovery and eligible")),
      textInput(paste0("gate", gate, "_stop"), "Stop treatment when",
                saved(paste0("gate", gate, "_stop"), if (gate == 1L) "Nonresponse, toxicity, or other discontinuation" else "Relapse, toxicity, or ineligibility")),
      lapply(seq_len(read_arm_count()), function(i) numericInput(
        paste0("gate", gate, "_p_", i), paste("Arm", i, "conditional probability of continuing"),
        saved(paste0("gate", gate, "_p_", i), 1), min = 0, max = 1, step = 0.05)),
      numericInput(paste0("gate", gate, "_hr"), "Post-stop OS hazard / stage-1 OS hazard",
                   saved(paste0("gate", gate, "_hr"), 1), min = 0.001, step = 0.1),
      helpText("Probabilities apply among patients alive, followed, and still on the pathway at this decision. These are combined continuation probabilities, separate from the Truth tab's binary response. Reason labels are descriptive; individual reasons are not sampled."),
      helpText("Consolidation uses the stage-1 OS hazard. After stopping, the selected hazard multiplier applies for all remaining follow-up. Neither decision causes censoring.")
    )
  }
  output$continuation1_controls <- renderUI(continuation_controls(1L))
  output$continuation2_controls <- renderUI(continuation_controls(2L))

  output$timing_controls <- renderUI({
    defs <- definitions()
    
    if (length(defs$stages) == 1L) {
      return(
        helpText(
          "Single-stage model: no stage-transition time."
        )
      )
    }
    
    if (aml_enabled()) {
      return(helpText("AML transition times are calculated from the phase cycle counts below."))
    }
    numericInput(
      "stage2_time",
      "Maintenance start / continuation decision time (t)",
      value = saved(
        "stage2_time",
        1
      ),
      min = 0.01,
      step = 0.1
    )
  })
  
  
  # ==========================================================================
  # 10 | DESIGN: READ SECOND-STAGE BRANCH
  # ==========================================================================
  
  read_branch <- function(prefix, name, drugs) {
    action <- input[[
      paste0(prefix, "action")
    ]]
    
    if (is.null(action)) {
      stop(
        "Waiting for second-stage controls."
      )
    }
    
    if (action == "fixed") {
      treatment <- input[[
        paste0(prefix, "fixed")
      ]]
      
      if (length(treatment) != 1L ||
          !treatment %in% drugs) {
        stop(
          "Select a valid second-stage treatment."
        )
      }
      
      return(
        list(
          name = name,
          action = "fixed",
          treatments = treatment,
          allocation = 1
        )
      )
    }
    
    treatments <- input[[
      paste0(prefix, "treatments")
    ]]
    
    if (length(treatments) < 2L ||
        any(!treatments %in% drugs)) {
      stop(
        "Select at least two treatments for re-randomization."
      )
    }
    
    list(
      name = name,
      action = "random",
      treatments = treatments,
      
      allocation = parse_ratio(
        input[[
          paste0(prefix, "ratio")
        ]] %||% "",
        
        length(treatments)
      )
    )
  }
  
  
  # ==========================================================================
  # 11 | DESIGN: BUILD DESIGN OBJECT
  # Stage 2 always uses explicitly selected assignment rules.
  # ==========================================================================
  
  design_state <- reactive({
    safe_state({
      defs <- definitions()
      n <- read_arm_count()
      
      # Initial sample size
      initial_n <- read_number(
        "initial_n",
        "initial sample size",
        lower = 2
      )
      
      if (initial_n != floor(initial_n)) {
        stop("Initial sample size must be an integer.")
      }
      
      # Common administrative follow-up cutoff
      admin_cutoff <- read_number(
        if (aml_enabled()) "aml_admin_cutoff" else "admin_cutoff",
        "maximum follow-up"
      )
      
      if (admin_cutoff <= 0) {
        stop("Maximum follow-up must be positive.")
      }
      
      allocation <- parse_ratio(
        input$initial_ratio %||% "",
        n
      )
      
      arm_names <- vapply(
        seq_len(n),
        
        function(i) {
          trimws(
            input[[
              paste0("arm_name_", i)
            ]] %||% ""
          )
        },
        
        character(1)
      )
      
      if (any(!nzchar(arm_names)) ||
          anyDuplicated(arm_names)) {
        stop(
          "Arm labels must be nonempty and distinct."
        )
      }
      
      has_stage2 <- length(defs$stages) == 2L
      schedule <- if (aml_enabled()) aml_schedule(
        read_number("aml_induction_cycles", "induction cycles", 1, 2),
        read_number("aml_consolidation_cycles", "consolidation cycles", 1, 4),
        read_number("aml_maintenance_cycles", "maintenance cycles", 1, 36)
      ) else NULL
      transition_time <- NULL

      if (!is.null(schedule)) {
        transition_time <- schedule$ends[["consolidation"]]
      } else if (has_stage2) {
        transition_time <- read_number(
          "stage2_time",
          "stage-2 time"
        )
        
        if (transition_time <= 0) {
          stop(
            "Stage-2 time must be positive."
          )
        }
      }
      
      if (has_stage2 && admin_cutoff <= transition_time) {
        stop("Maximum follow-up must exceed the stage-2 start time.")
      }
      
      aml <- if (!is.null(schedule)) read_aml(n) else NULL
      if (!is.null(aml)) {
        aml$schedule <- schedule
        if (isTRUE(input$aml_enable_post_maintenance_hr)) {
          aml$post_maintenance_hr <- read_number(
            "aml_post_maintenance_hr", "post-maintenance hazard multiplier", lower = 0
          )
        }
      }
      continuation <- if (!is.null(aml)) {
        list(
          list(enabled = TRUE, time = schedule$ends[["induction"]],
            stop_hr = read_number("aml_stop1_hr", "post-induction stop hazard multiplier", lower = 0.001)),
          list(enabled = TRUE, time = transition_time,
            stop_hr = read_number("aml_stop2_hr", "post-consolidation stop hazard multiplier", lower = 0.001))
        )
      } else lapply(1:2, function(g) {
        enabled <- has_stage2 && isTRUE(input[[paste0("gate", g, "_enabled")]])
        list(enabled = enabled,
             time = if (g == 1L && enabled) read_number("consolidation_time", "consolidation time", lower = 0.001) else transition_time,
             probability = if (enabled) vapply(seq_len(n), function(i)
               read_number(paste0("gate", g, "_p_", i), "continuation probability", 0, 1), numeric(1)) else rep(1, n),
             stop_hr = if (enabled) read_number(paste0("gate", g, "_hr"), "post-stop hazard multiplier", lower = 0.001) else 1,
             continue_label = input[[paste0("gate", g, "_continue")]] %||% "Eligible and continuing",
             stop_label = input[[paste0("gate", g, "_stop")]] %||% "Stop treatment")
      })
      if (continuation[[1]]$enabled && continuation[[1]]$time >= transition_time)
        stop("Consolidation must start before maintenance.")

      arms <- lapply(seq_len(n), function(i) {
        treatment <- input[[
          paste0("arm_drug_", i)
        ]]
        
        if (length(treatment) != 1L ||
            !treatment %in% defs$drugs) {
          stop(
            "Select an initial treatment for every arm."
          )
        }
        
        prefix <- paste0(
          "s",
          i,
          "_"
        )
        
        branches <- list()
        response_based <- FALSE
        
        if (!is.null(aml)) {
          branches <- list(list(name = "All eligible", action = "fixed",
            treatments = treatment, allocation = 1))
        } else if (has_stage2) {
          rule <- input[[
            paste0(prefix, "rule")
          ]]
          
          if (is.null(rule)) {
            stop(
              "Waiting for second-stage assignment rules."
            )
          }
          
          response_based <- response_enabled() &&
            identical(rule, "response")
          
          if (response_based) {
            branches <- list(
              read_branch(
                paste0(prefix, "r1_"),
                "Responder",
                defs$drugs
              ),
              
              read_branch(
                paste0(prefix, "r0_"),
                "Nonresponder",
                defs$drugs
              )
            )
            
          } else {
            branches <- list(
              read_branch(
                paste0(prefix, "all_"),
                "All eligible",
                defs$drugs
              )
            )
          }
        }
        
        list(
          name = arm_names[i],
          treatment = treatment,
          response_based = response_based,
          branches = branches
        )
      })
      
      list(
        stages = defs$stages,
        transition_time = transition_time,
        continuation = continuation,
        aml = aml,
        allocation = allocation,
        arms = arms,
        
        recruitment = list(
          initial_n = as.integer(initial_n),
          additional_n = 0,
          entry_time = 0
        ),
        
        administrative_censoring = list(
          type = "fixed",
          cutoff = admin_cutoff
        )
      )
    })
  })
  
  
  # ==========================================================================
  # 12 | DISPLAY: VALIDATION AND FLOWCHART
  # ==========================================================================
  
  output$truth_status <- renderUI({
    state <- truth_state()
    
    if (!state$ok) {
      div(
        class = "alert alert-info",
        state$message
      )
    }
  })
  
  output$design_status <- renderUI({
    state <- design_state()
    
    if (!state$ok) {
      div(
        class = "alert alert-info",
        state$message
      )
    }
  })
  
  output$trial_flow <- renderGrViz({
    state <- design_state()
    
    validate(
      need(
        state$ok,
        state$message %||% "Complete the trial design."
      )
    )
    
    grViz(
      design_to_dot(state$value)
    )
  })
  
  
  # ==========================================================================
  # 13 | DISPLAY: INSPECT PARAMETER OBJECTS
  # ==========================================================================
  
  output$truth_object <- renderPrint({
    state <- truth_state()
    
    if (state$ok) {
      str(state$value)
    } else {
      cat(state$message)
    }
  })
  
  output$design_object <- renderPrint({
    state <- design_state()
    
    if (state$ok) {
      str(state$value)
    } else {
      cat(state$message)
    }
  })
  
  
  # ==========================================================================
  # 14 | DATA GENERATION — RESERVED
  # ==========================================================================
  
  
  # ==========================================================================
  # 15 | SIMULATION: IN-MEMORY COLLECTION AND RESULTS
  # ==========================================================================
  
  dataset_run <- reactiveVal(NULL)
  analysis_run <- reactiveVal(NULL)
  
  dataset_message <- reactiveVal("No datasets generated or loaded.")
  analysis_message <- reactiveVal("No analysis run.")
  
  comparison_count <- reactiveVal(1L)
  
  read_integer <- function(id, label, lower = 1,
                           upper = .Machine$integer.max) {
    x <- read_number(id, label, lower, upper)
    
    if (x != floor(x)) {
      stop(paste(label, "must be an integer."))
    }
    
    as.integer(x)
  }
  
  output_root <- function() {
    root <- trimws(input$sim_output_root %||% "")
    
    if (!nzchar(root)) {
      stop("Enter an output folder.")
    }
    
    path.expand(root)
  }
  
  
  # ==========================================================================
  # 16 | SIMULATION: RETAIN COLLECTION AND SAVE TO DISK
  # Memory remains available even if disk saving fails.
  # ==========================================================================
  
  retain_collection <- function(bundle, prefix = "run") {
    dataset_run(list(
      bundle = bundle,
      directory = NULL
    ))
    
    analysis_run(NULL)
    analysis_message("No analysis run for this collection.")
    
    updateNumericInput(
      session,
      "preview_dataset",
      value = 1,
      min = 1,
      max = length(bundle$datasets)
    )
    
    save_result <- safe_state({
      directory <- new_run_directory(
        output_root(),
        prefix = prefix
      )
      
      saveRDS(
        bundle,
        file.path(directory, "datasets.rds")
      )
      
      directory
    })
    
    if (save_result$ok) {
      dataset_run(list(
        bundle = bundle,
        directory = save_result$value
      ))
      
      dataset_message(paste0(
        length(bundle$datasets),
        " datasets retained in memory.\n",
        "Saved to:\n",
        save_result$value,
        "/datasets.rds"
      ))
      
    } else {
      dataset_message(paste0(
        length(bundle$datasets),
        " datasets retained in memory.\n",
        "Disk saving failed: ",
        save_result$message
      ))
      
      showNotification(
        "Datasets are in memory, but automatic saving failed.",
        type = "error",
        duration = NULL
      )
    }
  }
  
  
  # ==========================================================================
  # 17 | SIMULATION: GENERATE THE DATASET COLLECTION
  # Snapshot Truth and Design before generation.
  # ==========================================================================
  
  observeEvent(input$generate_datasets, {
    result <- safe_state({
      truth <- truth_state()
      design <- design_state()
      
      if (!truth$ok) stop(truth$message)
      if (!design$ok) stop(design$message)
      
      repetitions <- read_integer(
        "sim_reps",
        "Number of datasets"
      )
      
      seed <- read_integer(
        "sim_seed",
        "Random seed",
        lower = 0
      )
      
      truth_snapshot <- truth$value
      design_snapshot <- design$value
      
      if (is.null(design_snapshot$recruitment) ||
          is.null(design_snapshot$administrative_censoring)) {
        stop("Add initial sample size and administrative cutoff first.")
      }
      
      # Validate the requested output root before doing the work.
      output_root()
      
      set.seed(seed)
      
      datasets <- vector(
        "list",
        repetitions
      )
      
      withProgress(
        message = "Generating datasets",
        value = 0,
        
        {
          for (i in seq_len(repetitions)) {
            datasets[[i]] <- generate_trial(
              truth_snapshot,
              design_snapshot
            )
            
            if (i == 1L ||
                i %% max(1L, repetitions %/% 100L) == 0L ||
                i == repetitions) {
              setProgress(
                value = i / repetitions,
                detail = paste(i, "of", repetitions)
              )
            }
          }
        }
      )
      
      names(datasets) <- sprintf(
        "dataset_%05d",
        seq_len(repetitions)
      )
      
      list(
        format_version = "FDA_COP_datasets_v1",
        generated_at = Sys.time(),
        seed = seed,
        rng_kind = RNGkind(),
        repetitions = repetitions,
        truth = truth_snapshot,
        design = design_snapshot,
        datasets = datasets,
        session_info = sessionInfo()
      )
    })
    
    if (!result$ok) {
      showNotification(
        result$message,
        type = "error",
        duration = NULL
      )
      
      return()
    }
    
    retain_collection(result$value)
  })
  
  
  # ==========================================================================
  # 18 | SIMULATION: LOAD A PREVIOUS COLLECTION
  # ==========================================================================
  
  observeEvent(input$load_datasets, {
    req(input$load_datasets$datapath)
    
    result <- safe_state({
      bundle <- readRDS(
        input$load_datasets$datapath
      )
      
      if (!is.list(bundle) ||
          !identical(
            bundle$format_version,
            "FDA_COP_datasets_v1"
          ) ||
          !is.list(bundle$datasets) ||
          !length(bundle$datasets) ||
          length(bundle$design$arms) < 2L) {
        stop("This is not a supported FDA_COP dataset collection.")
      }
      
      required <- c(
        "id", "arm", "time", "event"
      )
      
      valid <- vapply(
        bundle$datasets,
        
        function(d) {
          if (!is.data.frame(d) ||
              !all(required %in% names(d)) ||
              !nrow(d)) {
            return(FALSE)
          }
          
          all(is.finite(d$time)) &&
            all(d$time >= 0) &&
            all(d$event %in% c(0, 1)) &&
            all(d$arm %in% seq_along(bundle$design$arms))
        },
        
        logical(1)
      )
      
      if (!all(valid)) {
        stop("One or more saved datasets are invalid.")
      }
      
      bundle
    })
    
    if (!result$ok) {
      showNotification(
        result$message,
        type = "error",
        duration = NULL
      )
      
      return()
    }
    
    retain_collection(
      result$value,
      prefix = "loaded"
    )
  })
  
  
  # ==========================================================================
  # 19 | ANALYZE: MULTIPLE COMPARISON CONTROLS
  # Choices come from the SAVED design, not current Design-tab inputs.
  # ==========================================================================

  output$true_hr_stage_table <- renderTable({
    run <- dataset_run()
    if (is.null(run)) return(NULL)
    truth <- run$bundle$truth
    design <- run$bundle$design
    ratio <- function(ref, cmp) {
      if (ref == 0 && cmp == 0) NA_real_ else cmp / ref
    }
    row <- function(stage, ref_label, cmp_label, ref_h, cmp_h) {
      data.frame(Stage = stage, Reference = ref_label, Comparison = cmp_label,
        `Reference hazard` = signif(ref_h, 5), `Comparison hazard` = signif(cmp_h, 5),
        `True HR` = signif(ratio(ref_h, cmp_h), 5), check.names = FALSE)
    }
    if (!is.null(design$aml)) {
      arms <- design$arms
      ref <- soc_arm_index(arms)
      arm_labels <- vapply(arms, `[[`, character(1), "name")
      covariates <- lapply(design$aml$covariates, function(x) 0)
      rates <- aml_rates(truth, design, seq_along(arms), covariates, 0L)
      phases <- c(induction = "Induction", consolidation = "Consolidation",
        maintenance = "Maintenance")
      if (!is.null(design$aml$post_maintenance_hr)) {
        phases <- c(phases, post_maintenance = "After planned maintenance")
      }
      return(do.call(rbind, lapply(names(phases), function(phase) {
        do.call(rbind, lapply(setdiff(seq_along(arms), ref), function(i) {
          row(phases[[phase]], arm_labels[ref], arm_labels[i], rates[[phase]][ref], rates[[phase]][i])
        }))
      })))
    }
    rows <- truth$survival
    stage_names <- design$stages
    if (is.null(stage_names)) stage_names <- c("Stage 1", "Stage 2")
    labels <- ifelse(rows$stage == 1L, rows$first,
      paste(rows$first, "→", rows$current))
    labels <- ifelse(is.na(rows$response), labels,
      paste0(labels, " | R=", rows$response))
    result <- list()
    for (stage in sort(unique(rows$stage))) {
      part <- which(rows$stage == stage)
      if (length(part) < 2L) next
      soc <- intersect(part, intersect(soc_indices(rows$first), soc_indices(rows$current)))
      pairs <- if (length(soc)) {
        candidates <- setdiff(part, soc)
        if (!length(candidates)) next
        t(as.matrix(expand.grid(soc, candidates)))
      } else utils::combn(part, 2L)
      for (k in seq_len(ncol(pairs))) {
        reference <- pairs[1L, k]
        comparison <- pairs[2L, k]
        # Response strata must match for an interpretable conditional ratio.
        if (!identical(rows$response[reference], rows$response[comparison]) &&
            !(is.na(rows$response[reference]) && is.na(rows$response[comparison]))) next
        ref_h <- rows$hazard[reference]
        cmp_h <- rows$hazard[comparison]
        stage_label <- if (stage <= length(stage_names)) stage_names[stage] else paste("Stage", stage)
        result[[length(result) + 1L]] <- row(stage_label, labels[reference],
          labels[comparison], ref_h, cmp_h)
      }
    }
    if (!length(result)) return(NULL)
    do.call(rbind, result)
  }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = FALSE)

  output$true_hr_overall_note <- renderUI({
    run <- dataset_run()
    if (is.null(run)) return(helpText("Generate or load datasets first."))
    helpText("The full randomized-arm HR is generally time-varying under a multi-stage model. The values below are marginal instantaneous HRs derived numerically from the saved true survival curves; they are not a single Cox-model HR or an isolated maintenance effect.")
  })

  output$true_hr_overall_table <- renderTable({
    run <- dataset_run()
    if (is.null(run)) return(NULL)
    truth <- run$bundle$truth
    design <- run$bundle$design
    if (length(design$arms) < 2L) return(NULL)
    cutoff <- design$administrative_censoring$cutoff
    if (!is.finite(cutoff) || cutoff <= 0) return(NULL)
    times <- cutoff * c(0.1, 0.25, 0.5, 0.75, 0.9)
    eps <- max(1e-5, cutoff * 1e-5)
    arm_surv <- lapply(seq_along(design$arms), function(i) {
      before <- true_arm_survival(pmax(times - eps, 0), truth, design, i)
      after <- true_arm_survival(times + eps, truth, design, i)
      - (log(pmax(after, .Machine$double.xmin)) -
           log(pmax(before, .Machine$double.xmin))) /
        (times + eps - pmax(times - eps, 0))
    })
    ref <- soc_arm_index(design$arms)
    result <- lapply(setdiff(seq_along(design$arms), ref), function(i) {
      hr <- arm_surv[[i]] / arm_surv[[ref]]
      hr[is.nan(hr)] <- NA_real_
      data.frame(
        `Time` = signif(times, 4),
        `Reference` = design$arms[[ref]]$name,
        `Comparison` = design$arms[[i]]$name,
        `True marginal HR(t)` = signif(hr, 4), check.names = FALSE
      )
    })
    do.call(rbind, result)
  }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = FALSE)
  
  observeEvent(input$add_comparison, {
    comparison_count(
      comparison_count() + 1L
    )
  })
  
  observeEvent(input$remove_comparison, {
    comparison_count(
      max(1L, comparison_count() - 1L)
    )
  })
  
  output$direct_comparison_controls <- renderUI({
    run <- dataset_run()
    
    if (is.null(run)) {
      return(
        helpText(
          "Generate or load datasets first."
        )
      )
    }
    
    arms <- run$bundle$design$arms
    ids <- as.character(seq_along(arms))
    
    choices <- setNames(
      ids,
      vapply(
        seq_along(arms),
        
        function(i) {
          paste0(i, ": ", arms[[i]]$name)
        },
        
        character(1)
      )
    )
    
    ref_default <- soc_arm_index(arms)
    comparisons <- ids[-ref_default]
    tagList(
      lapply(seq_len(comparison_count()), function(j) {
        ref_id <- paste0("cmp_ref_", j)
        cmp_id <- paste0("cmp_arm_", j)
        
        ref <- saved(ref_id, ids[ref_default])
        if (!ref %in% ids) ref <- ids[ref_default]
        cmp <- saved(cmp_id, comparisons[min(j, length(comparisons))])
        if (!cmp %in% ids || cmp == ref) cmp <- setdiff(ids, ref)[1L]
        
        tagList(
          h5(paste("Comparison", j)),
          
          fluidRow(
            column(
              6,
              
              selectInput(
                ref_id,
                "Reference",
                choices,
                selected = ref
              )
            ),
            
            column(
              6,
              
              selectInput(
                cmp_id,
                "Comparison",
                choices,
                selected = cmp
              )
            )
          )
        )
      })
    )
  })
  
  
  # ==========================================================================
  # 20 | ANALYZE: READ DIRECT-ANALYSIS SETTINGS
  # ==========================================================================

  analysis_covariates <- reactive({
    run <- dataset_run()
    if (is.null(run) || is.null(run$bundle$design$aml)) return(character())
    names(run$bundle$design$aml$covariates) %||% character()
  })

  output$direct_covariate_controls <- renderUI({
    checkboxGroupInput("direct_covariates", "Baseline adjustment covariates",
      choices = analysis_covariates(), selected = intersect(input$direct_covariates, analysis_covariates()))
  })
  output$direct_formula <- renderText({
    paste("Surv(time, event) ~", paste(c("arm", input$direct_covariates), collapse = " + "))
  })

  output$timecox_covariate_controls <- renderUI({
    checkboxGroupInput("timecox_covariates", "Baseline adjustment covariates",
      choices = analysis_covariates(), selected = intersect(input$timecox_covariates, analysis_covariates()))
  })
  output$timecox_formula <- renderText({
    paste("Surv(start, stop, event) ~", paste(c("arm * maintenance(t)", input$timecox_covariates), collapse = " + "))
  })
  output$timecox_comparison_controls <- renderUI({
    run <- dataset_run()
    if (is.null(run)) return(helpText("Generate or load datasets first."))
    arms <- run$bundle$design$arms
    choices <- setNames(as.character(seq_along(arms)), vapply(arms, `[[`, character(1), "name"))
    ref <- soc_arm_index(arms)
    tagList(
      selectInput("timecox_reference", "Reference arm", choices, selected = as.character(ref)),
      selectInput("timecox_comparison", "Comparison arm", choices,
        selected = as.character(setdiff(seq_along(arms), ref)[1L]))
    )
  })
  
  direct_settings <- reactive({
    safe_state({
      run <- dataset_run()
      
      if (is.null(run)) {
        stop("Generate or load datasets first.")
      }
      
      arms <- run$bundle$design$arms
      valid_ids <- as.character(seq_along(arms))
      
      comparisons <- do.call(
        rbind,
        
        lapply(seq_len(comparison_count()), function(j) {
          ref <- input[[paste0("cmp_ref_", j)]]
          cmp <- input[[paste0("cmp_arm_", j)]]
          
          if (length(ref) != 1L ||
              length(cmp) != 1L ||
              !ref %in% valid_ids ||
              !cmp %in% valid_ids) {
            stop("Select valid arms for every comparison.")
          }
          
          if (ref == cmp) {
            stop("Reference and comparison arms must differ.")
          }
          
          r <- as.integer(ref)
          c <- as.integer(cmp)
          
          data.frame(
            comparison_id = j,
            reference = r,
            comparison = c,
            
            label = paste0(
              arms[[c]]$name,
              " vs ",
              arms[[r]]$name
            ),
            
            stringsAsFactors = FALSE
          )
        })
      )
      
      keys <- paste(
        comparisons$reference,
        comparisons$comparison,
        sep = ":"
      )
      
      if (anyDuplicated(keys)) {
        stop("Remove duplicate comparison rows.")
      }
      
      alpha <- read_number(
        "analysis_alpha",
        "Significance level"
      )
      
      if (alpha <= 0 || alpha >= 1) {
        stop("Significance level must be between 0 and 1.")
      }
      
      test <- input$direct_test
      
      if (!test %in% c("cox", "logrank")) {
        stop("Select a supported direct analysis.")
      }
      
      if (test == "cox" &&
          input$direct_variance == "robust" &&
          input$direct_ties == "exact") {
        stop("Robust Cox variance requires Efron or Breslow ties.")
      }
      
      list(
        comparisons = comparisons,
        test = test,
        covariates = {
          selected <- input$direct_covariates %||% character()
          if (!all(selected %in% analysis_covariates())) stop("Unknown adjustment covariate.")
          if (test != "cox" && length(selected)) stop("Covariate adjustment requires Cox regression.")
          selected
        },
        variance = input$direct_variance,
        ties = input$direct_ties,
        alpha = alpha,
        sided = input$analysis_sided,
        adjustment = input$direct_adjustment
      )
    })
  })
  
  
  # ==========================================================================
  # 21 | ANALYZE: RUN DIRECT ANALYSES ON EXISTING DATASETS
  # Does not call generate_trial() or change the random seed.
  # ==========================================================================
  
  observeEvent(input$run_direct_analysis, {
    result <- safe_state({
      run <- dataset_run()
      state <- direct_settings()
      
      if (!state$ok) stop(state$message)
      
      settings <- state$value
      comparisons <- settings$comparisons
      datasets <- run$bundle$datasets
      
      rows <- vector(
        "list",
        length(datasets)
      )
      
      withProgress(
        message = "Analyzing saved datasets",
        value = 0,
        
        {
          for (i in seq_along(datasets)) {
            one <- do.call(
              rbind,
              
              lapply(seq_len(nrow(comparisons)), function(j) {
                fit <- analyze_direct(
                  datasets[[i]],
                  reference = comparisons$reference[j],
                  comparison = comparisons$comparison[j],
                  settings = settings
                )
                
                fit$dataset_id <- i
                fit$comparison_id <- j
                fit$comparison <- comparisons$label[j]
                fit$alpha <- settings$alpha
                
                fit
              })
            )
            
            # Preserve the planned family size when a fit fails.
            # Failed tests remain NA in reported results.
            p_for_adjustment <- ifelse(
              one$ok & is.finite(one$p),
              one$p,
              1
            )
            
            one$p_adjusted <- p.adjust(
              p_for_adjustment,
              method = settings$adjustment
            )
            
            one$p_adjusted[
              !one$ok | !is.finite(one$p)
            ] <- NA_real_
            
            one$reject <- one$p_adjusted < settings$alpha
            
            rows[[i]] <- one
            
            if (i == 1L ||
                i %% max(1L, length(datasets) %/% 100L) == 0L ||
                i == length(datasets)) {
              setProgress(
                value = i / length(datasets),
                detail = paste(i, "of", length(datasets))
              )
            }
          }
        }
      )
      
      details <- do.call(
        rbind,
        rows
      )
      
      list(
        analyzed_at = Sys.time(),
        dataset_generated_at = run$bundle$generated_at,
        dataset_seed = run$bundle$seed,
        dataset_count = length(datasets),
        settings = settings,
        
        summary = summarize_direct(
          details,
          comparisons
        ),
        
        details = details,
        session_info = sessionInfo()
      )
    })
    
    if (!result$ok) {
      showNotification(
        result$message,
        type = "error",
        duration = NULL
      )
      
      return()
    }
    
    # Retain analysis even if saving fails.
    analysis_run(result$value)
    
    save_result <- safe_state({
      run <- dataset_run()
      
      # Retry collection saving if generation-time saving failed.
      if (is.null(run$directory)) {
        run$directory <- new_run_directory(
          output_root(),
          prefix = "run"
        )
        
        saveRDS(
          run$bundle,
          file.path(run$directory, "datasets.rds")
        )
        
        dataset_run(run)
        
        dataset_message(paste0(
          length(run$bundle$datasets),
          " datasets in memory.\nSaved to:\n",
          run$directory,
          "/datasets.rds"
        ))
      }
      
      directory <- new_run_directory(
        file.path(run$directory, "analyses"),
        prefix = "direct"
      )
      
      saveRDS(
        result$value,
        file.path(directory, "analysis.rds")
      )
      
      write.csv(
        result$value$summary,
        file.path(directory, "summary.csv"),
        row.names = FALSE
      )
      
      directory
    })
    
    if (save_result$ok) {
      analysis_message(paste0(
        "Analysis complete.\nSaved to:\n",
        save_result$value
      ))
      
    } else {
      analysis_message(paste0(
        "Analysis complete and retained in memory.\n",
        "Disk saving failed: ",
        save_result$message
      ))
    }
  })
  
  
  # ==========================================================================
  # 22 | DISPLAY: STATUS, DATA PREVIEW AND RESULTS
  # ==========================================================================

  timecox_run <- reactiveVal(NULL)
  timecox_message <- reactiveVal("No time-dependent Cox analysis run.")
  observeEvent(dataset_run(), {
    timecox_run(NULL)
    timecox_message("No time-dependent Cox analysis for this collection.")
  })

  observeEvent(input$run_timecox, {
    attempt <- safe_state({
      run <- dataset_run()
      if (is.null(run) || is.null(run$bundle$design$aml)) stop("Generate or load AML datasets first.")
      reference <- as.integer(input$timecox_reference)
      comparison <- as.integer(input$timecox_comparison)
      arms <- run$bundle$design$arms
      if (anyNA(c(reference, comparison)) || reference == comparison ||
          !all(c(reference, comparison) %in% seq_along(arms))) stop("Choose distinct valid arms.")
      covariates <- input$timecox_covariates %||% character()
      if (!all(covariates %in% analysis_covariates())) stop("Unknown adjustment covariate.")
      alpha <- read_number("timecox_alpha", "Significance level", lower = 0.001, upper = 0.999)
      settings <- list(covariates = covariates, ties = input$timecox_ties,
        sided = input$timecox_sided, alpha = alpha)
      datasets <- run$bundle$datasets
      withProgress(message = "Running time-dependent Cox", value = 0, {
        details <- lapply(seq_along(datasets), function(i) {
          fit <- analyze_aml_timecox(datasets[[i]], run$bundle$design,
            reference, comparison, settings)
          fit$dataset_id <- i
          fit$comparison_id <- match(fit$phase, c("Outside maintenance", "During maintenance"))
          fit$comparison <- paste(arms[[comparison]]$name, "vs", arms[[reference]]$name,
            "-", fit$phase)
          fit$alpha <- alpha
          fit$p_adjusted <- fit$p
          if (i == 1L || i %% max(1L, length(datasets) %/% 100L) == 0L || i == length(datasets))
            setProgress(value = i / length(datasets))
          fit
        })
      })
      details <- do.call(rbind, details)
      comparisons <- data.frame(label = unique(details$comparison), stringsAsFactors = FALSE)
      summary <- summarize_direct(details, comparisons)
      summary$converged <- paste0(summary$successful, "/", summary$repetitions)
      summary <- summary[c("comparison", "converged", "mean_hr", "mean_log_hr",
        "empirical_sd", "mean_se", "rejection_rate", "monte_carlo_se")]
      list(summary = summary, details = details, settings = settings,
        analyzed_at = Sys.time())
    })
    if (!attempt$ok) {
      showNotification(attempt$message, type = "error", duration = NULL)
      return()
    }
    timecox_run(attempt$value)
    timecox_message("Time-dependent Cox analysis completed in memory.")
  })

  output$timecox_status <- renderText({ timecox_message() })
  output$timecox_summary <- renderTable({
    result <- timecox_run()
    if (is.null(result)) return(NULL)
    result$summary
  }, digits = 4, striped = TRUE, rownames = FALSE)

  output$cop_comparison_controls <- renderUI({
    run <- dataset_run()
    if (is.null(run)) return(helpText("Generate or load AML datasets first."))
    arms <- run$bundle$design$arms
    choices <- setNames(as.character(seq_along(arms)), vapply(arms, `[[`, character(1), "name"))
    soc <- soc_indices(vapply(arms, `[[`, character(1), "treatment"))
    ref <- if (length(soc)) soc[1L] else 2L
    tagList(
      selectInput("cop_reference", "Sequence to scale (usually SOC → SOC)", choices,
        selected = as.character(ref)),
      selectInput("cop_comparison", "Unchanged comparison (usually Drug → Drug)", choices,
        selected = as.character(setdiff(seq_along(arms), ref)[1L]))
    )
  })
  output$cop_covariate_controls <- renderUI({
    checkboxGroupInput("cop_covariates", "Baseline adjustment covariates",
      choices = analysis_covariates(),
      selected = intersect(input$cop_covariates, analysis_covariates()))
  })
  output$cop_formula <- renderText({
    paste("Surv(time*(lambda), event*(lambda)) ~",
      paste(c("arm", input$cop_covariates), collapse = " + "))
  })
  cop_run <- reactiveVal(NULL)
  cop_message <- reactiveVal("No COP sensitivity analysis run.")
  observeEvent(dataset_run(), {
    cop_run(NULL)
    cop_message("No COP sensitivity analysis for this collection.")
  })
  observeEvent(input$run_cop, {
    attempt <- safe_state({
      run <- dataset_run()
      if (is.null(run)) stop("Generate or load datasets first.")
      design <- run$bundle$design
      if (length(design$stages) != 2L || is.null(design$transition_time))
        stop("COP needs a two-stage design with a stage-2 transition time.")
      if (length(design$arms) != 2L) stop("This special-case tab requires exactly two arms.")
      reference <- as.integer(input$cop_reference)
      comparison <- as.integer(input$cop_comparison)
      if (anyNA(c(reference, comparison)) || reference == comparison ||
          !all(c(reference, comparison) %in% 1:2)) stop("Choose distinct valid sequences.")
      covariates <- input$cop_covariates %||% character()
      if (!all(covariates %in% analysis_covariates())) stop("Unknown adjustment covariate.")
      max_lambda <- read_number("cop_lambda_max", "Maximum multiplier", 1.1, 20)
      ngrid <- as.integer(read_number("cop_grid", "Grid points", 5, 201))
      lambdas <- seq(1, max_lambda, length.out = ngrid)
      datasets <- run$bundle$datasets
      withProgress(message = "Running COP sensitivity", value = 0, {
        details <- do.call(rbind, lapply(seq_along(datasets), function(i) {
          fit <- analyze_cop_grid(datasets[[i]], design, reference, comparison,
            lambdas, covariates)
          fit$dataset_id <- i
          if (i == length(datasets) || i %% max(1L, length(datasets) %/% 100L) == 0L)
            setProgress(value = i / length(datasets))
          fit
        }))
      })
      means <- do.call(rbind, lapply(lambdas, function(lambda) {
        rows <- details[abs(details$lambda - lambda) < 1e-9 & details$ok, , drop = FALSE]
        maint <- details[abs(details$lambda - lambda) < 1e-9 & details$maintenance_ok, , drop = FALSE]
        data.frame(lambda = lambda, converged = paste0(nrow(rows), "/", length(datasets)),
          mean_hr = if (nrow(rows)) mean(rows$hr) else NA_real_,
          mean_log_hr = if (nrow(rows)) mean(rows$log_hr) else NA_real_,
          maintenance_converged = paste0(nrow(maint), "/", length(datasets)),
          mean_maintenance_hr = if (nrow(maint)) mean(maint$maintenance_hr) else NA_real_)
      }))
      tipping <- do.call(rbind, lapply(split(details, details$dataset_id), function(d) {
        d <- d[order(d$lambda), , drop = FALSE]
        lambda_cb <- cop_tipping_lambda(d$lambda,
          ifelse(d$maintenance_ok, d$maintenance_log_hr, NA_real_))
        lambda_cc <- cop_tipping_lambda(d$lambda,
          ifelse(d$ok, d$log_hr, NA_real_))
        cc_b <- if (is.finite(lambda_cb) && is.finite(lambda_cc) &&
                    lambda_cc > 1) (lambda_cb - 1) / (lambda_cc - 1) else NA_real_
        data.frame(dataset_id = d$dataset_id[1L], lambda_cb = lambda_cb,
          lambda_cc = lambda_cc, cc_b = cc_b,
          cc_a = if (is.finite(cc_b)) 1 - cc_b else NA_real_)
      }))
      list(details = details, means = means, tipping = tipping,
        reference = reference, comparison = comparison)
    })
    if (!attempt$ok) {
      showNotification(attempt$message, type = "error", duration = NULL)
      return()
    }
    cop_run(attempt$value)
    cop_message("Sensitivity completed in memory. CC_B is exploratory, not a causally identified contribution estimate.")
  })
  output$cop_status <- renderText({ cop_message() })
  output$cop_summary <- renderTable({
    res <- cop_run()
    if (is.null(res)) return(NULL)
    baseline <- res$means[1L, ]
    tp <- res$tipping
    average <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
    data.frame(repetitions = nrow(tp), overall_converged = baseline$converged,
      maintenance_converged = baseline$maintenance_converged,
      baseline_mean_hr = baseline$mean_hr,
      baseline_maintenance_hr = baseline$mean_maintenance_hr,
      lambda_Cb_reached = paste0(sum(is.finite(tp$lambda_cb)), "/", nrow(tp)),
      lambda_Cc_reached = paste0(sum(is.finite(tp$lambda_cc)), "/", nrow(tp)),
      CC_B_available = paste0(sum(is.finite(tp$cc_b)), "/", nrow(tp)),
      mean_lambda_Cb = average(tp$lambda_cb),
      mean_lambda_Cc = average(tp$lambda_cc),
      mean_CC_B = average(tp$cc_b), mean_CC_A = average(tp$cc_a))
  }, digits = 4, rownames = FALSE, striped = TRUE)
  output$cop_plot <- renderPlot({
    res <- cop_run()
    if (is.null(res)) return(NULL)
    valid <- is.finite(res$means$mean_hr)
    if (!any(valid)) return(NULL)
    maint <- is.finite(res$means$mean_maintenance_hr)
    limits <- range(c(res$means$mean_hr[valid], res$means$mean_maintenance_hr[maint], 1))
    plot(res$means$lambda[valid], res$means$mean_hr[valid], type = "b", pch = 19,
      xlab = "Post-maintenance time multiplier on reference arm",
      ylab = "Mean estimated HR (comparison / reference)", ylim = limits)
    if (any(maint)) lines(res$means$lambda[maint], res$means$mean_maintenance_hr[maint],
      type = "b", pch = 17, col = "steelblue")
    abline(h = 1, col = "firebrick", lty = 2)
    legend("topright", c("Overall HR", "Maintenance-phase HR", "HR = 1"),
      col = c("black", "steelblue", "firebrick"), lty = c(1, 1, 2),
      pch = c(19, 17, NA_integer_), bty = "n")
  })
  output$cop_tipping_details <- renderTable({
    res <- cop_run()
    if (is.null(res)) return(NULL)
    utils::head(res$tipping, 100L)
  }, digits = 4, rownames = FALSE, striped = TRUE)
  
  output$dataset_status <- renderText({
    dataset_message()
  })
  
  output$analysis_status <- renderText({
    analysis_message()
  })
  
  output$dataset_preview <- renderTable({
    run <- dataset_run()
    req(run)
    
    i <- input$preview_dataset
    
    validate(
      need(
        length(i) == 1L &&
          is.finite(i) &&
          i == floor(i) &&
          i >= 1 &&
          i <= length(run$bundle$datasets),
        
        "Select an existing dataset number."
      )
    )
    
    head(
      run$bundle$datasets[[as.integer(i)]],
      20
    )
  }, digits = 4)
  
  output$direct_summary <- renderTable({
    result <- analysis_run()
    req(result)
    summary <- result$summary
    summary$converged <- paste0(summary$successful, "/", summary$repetitions)
    summary[c("comparison", "converged", "mean_events", "mean_hr",
      "mean_log_hr", "empirical_sd", "mean_se", "rejection_rate", "monte_carlo_se")]
  }, digits = 4)
  
  output$direct_details <- renderTable({
    result <- analysis_run()
    req(result)
    
    head(
      result$details,
      100
    )
  }, digits = 4)
  
  output$saved_settings <- renderPrint({
    run <- dataset_run()
    req(run)
    
    cat("DATASET GENERATION SETTINGS\n\n")
    
    str(list(
      generated_at = run$bundle$generated_at,
      seed = run$bundle$seed,
      repetitions = length(run$bundle$datasets),
      directory = run$directory,
      truth = run$bundle$truth,
      design = run$bundle$design
    ))
    
    result <- analysis_run()
    
    if (!is.null(result)) {
      cat("\n\nLAST COMPLETED ANALYSIS SETTINGS\n\n")
      str(result$settings)
    }
  })
  
  # ==========================================================================
  # 23 | DISPLAY: SHARED TRUE-SURVIVAL AND KAPLAN–MEIER PLOTS
  # Uses only the saved collection, not current Truth/Design edits.
  # ==========================================================================
  
  observeEvent(dataset_run(), {
    run <- dataset_run()
    req(run)
    
    updateNumericInput(
      session,
      "plot_dataset",
      value = 1,
      min = 1,
      max = length(run$bundle$datasets)
    )
  })
  
  
  output$shared_survival_plot <- plotly::renderPlotly({
    run <- dataset_run()
    
    validate(
      need(
        !is.null(run),
        "Generate or load datasets first."
      )
    )
    
    bundle <- run$bundle
    truth <- bundle$truth
    design <- bundle$design
    
    dataset_number <- input$plot_dataset
    
    validate(
      need(
        length(dataset_number) == 1L &&
          is.finite(dataset_number) &&
          dataset_number == floor(dataset_number) &&
          dataset_number >= 1 &&
          dataset_number <= length(bundle$datasets),
        
        "Select an existing dataset number."
      )
    )
    
    data <- bundle$datasets[[as.integer(dataset_number)]]
    
    cutoff <- design$administrative_censoring$cutoff
    n_arms <- length(design$arms)
    
    # Fixed color for each saved arm across both panels.
    colors <- grDevices::hcl.colors(
      n_arms,
      palette = "Dark 3"
    )
    
    # Include the transition exactly in the truth plotting grid.
    grid <- seq(
      0,
      cutoff,
      length.out = 501
    )
    
    if (length(design$stages) == 2L) {
      grid <- sort(unique(c(
        grid,
        design$transition_time,
        if (isTRUE(design$continuation[[1]]$enabled)) design$continuation[[1]]$time
      )))
    }
    
    truth_plot <- plotly::plot_ly()
    km_plot <- plotly::plot_ly()
    
    for (a in seq_len(n_arms)) {
      label <- design$arms[[a]]$name
      group <- paste0("arm_", a)
      color <- colors[a]
      
      # ----------------------------------------------------------------------
      # True survival: population curve, unaffected by censoring
      # ----------------------------------------------------------------------
      
      true_survival <- true_arm_survival(
        time = grid,
        truth = truth,
        design = design,
        arm_index = a
      )
      
      truth_plot <- plotly::add_trace(
        truth_plot,
        
        x = grid,
        y = true_survival,
        
        type = "scatter",
        mode = "lines",
        name = label,
        legendgroup = group,
        showlegend = TRUE,
        
        line = list(
          color = color,
          width = 2
        ),
        
        text = rep(label, length(grid)),
        
        hovertemplate = paste0(
          "%{text}",
          "<br>Time: %{x:.3f}",
          "<br>True survival: %{y:.4f}",
          "<extra></extra>"
        )
      )
      
      # ----------------------------------------------------------------------
      # KM: estimate from one simulated dataset
      # ----------------------------------------------------------------------
      
      arm_data <- data[
        data$arm == a,
        ,
        drop = FALSE
      ]
      
      if (!nrow(arm_data)) {
        next
      }
      
      fit <- survival::survfit(
        survival::Surv(time, event) ~ 1,
        data = arm_data,
        conf.type = "none"
      )
      
      km_time <- c(0, fit$time)
      km_survival <- c(1, as.numeric(fit$surv))
      
      km_plot <- plotly::add_trace(
        km_plot,
        
        x = km_time,
        y = km_survival,
        
        type = "scatter",
        mode = "lines",
        name = label,
        legendgroup = group,
        showlegend = FALSE,
        
        line = list(
          color = color,
          width = 2,
          shape = "hv"
        ),
        
        text = rep(label, length(km_time)),
        
        hovertemplate = paste0(
          "%{text}",
          "<br>Time: %{x:.3f}",
          "<br>KM survival: %{y:.4f}",
          "<extra></extra>"
        )
      )
      
      # Censoring marks, linked to the same arm legend group.
      censored <- which(fit$n.censor > 0)
      
      if (length(censored)) {
        km_plot <- plotly::add_trace(
          km_plot,
          
          x = fit$time[censored],
          y = as.numeric(fit$surv)[censored],
          
          type = "scatter",
          mode = "markers",
          name = label,
          legendgroup = group,
          showlegend = FALSE,
          
          marker = list(
            color = color,
            symbol = "line-ns-open",
            size = 8
          ),
          
          text = rep(label, length(censored)),
          
          hovertemplate = paste0(
            "%{text}",
            "<br>Censoring time: %{x:.3f}",
            "<br>KM survival: %{y:.4f}",
            "<extra></extra>"
          )
        )
      }
    }
    
    # ------------------------------------------------------------------------
    # Matching axes
    # ------------------------------------------------------------------------
    
    truth_plot <- plotly::layout(
      truth_plot,
      
      xaxis = list(
        title = if (is.null(design$aml$schedule)) "Time" else "Weeks from randomization",
        range = c(0, cutoff)
      ),
      
      yaxis = list(
        title = if (is.null(design$aml) || !length(design$aml$covariates)) "True survival" else "Model survival (averaged over covariates)",
        range = c(0, 1.02)
      )
    )
    
    km_plot <- plotly::layout(
      km_plot,
      
      xaxis = list(
        title = if (is.null(design$aml$schedule)) "Time" else "Weeks from randomization",
        range = c(0, cutoff)
      ),
      
      yaxis = list(
        title = "Kaplan–Meier survival",
        range = c(0, 1.02)
      )
    )
    
    figure <- plotly::subplot(
      truth_plot,
      km_plot,
      
      nrows = 2,
      shareX = TRUE,
      titleX = TRUE,
      titleY = TRUE,
      margin = 0.07
    )
    
    # ------------------------------------------------------------------------
    # Stage-transition markers in both panels
    # ------------------------------------------------------------------------
    
    shapes <- list()
    
    if (length(design$stages) == 2L) {
      tau <- design$transition_time
      
      shapes <- list(
        list(
          type = "line",
          xref = "x",
          yref = "y",
          x0 = tau,
          x1 = tau,
          y0 = 0,
          y1 = 1,
          
          line = list(
            color = "#808080",
            dash = "dash",
            width = 1
          )
        ),
        
        list(
          type = "line",
          xref = "x2",
          yref = "y2",
          x0 = tau,
          x1 = tau,
          y0 = 0,
          y1 = 1,
          
          line = list(
            color = "#808080",
            dash = "dash",
            width = 1
          )
        )
      )
      
      # With shareX=TRUE, both panels use the same x axis.
      shapes[[2]]$xref <- "x"
      if (isTRUE(design$continuation[[1]]$enabled)) {
        extra <- lapply(shapes, function(shape) {
          shape$x0 <- shape$x1 <- design$continuation[[1]]$time
          shape$line$color <- "#337ab7"
          shape
        })
        shapes <- c(shapes, extra)
      }
    }
    
    figure <- plotly::layout(
      figure,
      
      title = list(
        text = paste0(
          "True survival and observed KM",
          " — dataset ",
          dataset_number
        )
      ),
      
      legend = list(
        title = list(text = "Trial arms"),
        groupclick = "togglegroup"
      ),
      
      shapes = shapes,
      
      margin = list(
        t = 70,
        b = 60,
        l = 80,
        r = 30
      )
    )
    
    plotly::config(
      figure,
      displaylogo = FALSE
    )
  })
  
  # ==========================================================================
  # 24 | LOK07: SAVED-DESIGN COMPARISON OPTIONS
  # ==========================================================================
  
  lok07_result <- reactiveVal(NULL)
  
  lok07_message <- reactiveVal(
    "No Lok07 analysis run."
  )
  
  lok07_options <- reactive({
    run <- dataset_run()
    
    if (is.null(run)) return(NULL)
    
    lok07_candidates(
      run$bundle$design
    )
  })
  
  # Discard displayed results when the dataset collection changes.
  observeEvent(dataset_run(), {
    lok07_result(NULL)
    
    lok07_message(
      "No Lok07 analysis run for this collection."
    )
  })
  
  output$lok07_comparison_controls <- renderUI({
    options <- lok07_options()
    
    if (is.null(options) || nrow(options) == 0L) {
      return(
        tagList(
          selectInput(
            "lok07_choice",
            "Viable comparison",
            choices = c("None" = "")
          ),
          
          helpText(
            "No supported comparison in the saved design.",
            "Requires two different initial treatments and",
            "two-option re-randomization with a common target",
            "maintenance probability in both selected arms.",
            "Eligibility must be all eligible patients in both arms,",
            "or responders only in both arms."
          )
        )
      )
    }
    
    choices <- setNames(
      as.character(seq_len(nrow(options))),
      options$label
    )
    
    selectInput(
      "lok07_choice",
      "Viable comparison",
      choices = choices,
      selected = "1"
    )
  })
  
  selected_lok07 <- reactive({
    options <- lok07_options()
    choice <- suppressWarnings(
      as.integer(input$lok07_choice)
    )
    
    if (is.null(options) ||
        nrow(options) == 0L ||
        length(choice) != 1L ||
        is.na(choice) ||
        choice < 1L ||
        choice > nrow(options)) {
      return(NULL)
    }
    
    as.list(
      options[choice, , drop = FALSE]
    )
  })
  
  output$lok07_probability <- renderText({
    specification <- selected_lok07()
    
    if (is.null(specification)) {
      return("No viable comparison selected.")
    }
    
    paste0(
      "Known target-maintenance probability π = ",
      format(specification$pi, digits = 4),
      "\nTarget-maintenance weight = ",
      format(1 / specification$pi, digits = 4),
      "\nOther randomized maintenance: weight 0",
      "\nNot re-randomized: weight 1"
    )
  })
  
  
  # ==========================================================================
  # 25 | LOK07: RUN ON THE EXISTING DATASET COLLECTION
  # ==========================================================================
  
  observeEvent(input$run_lok07, {
    result <- safe_state({
      run <- dataset_run()
      
      if (is.null(run)) {
        stop("Generate or load datasets first.")
      }
      
      specification <- selected_lok07()
      
      if (is.null(specification)) {
        stop("No viable Lok07 comparison is available.")
      }
      
      alpha <- read_number(
        "lok07_alpha",
        "Lok07 significance level"
      )
      
      if (alpha <= 0 || alpha >= 1) {
        stop("Significance level must be between 0 and 1.")
      }
      
      settings <- list(
        alpha = alpha,
        sided = input$lok07_sided,
        probability_source = "known_design",
        weights = "time_independent",
        test = "robust_pseudo_score",
        variance = "sandwich",
        ties = "breslow"
      )
      
      datasets <- run$bundle$datasets
      rows <- vector("list", length(datasets))
      
      withProgress(
        message = "Running Lok07",
        value = 0,
        
        {
          for (i in seq_along(datasets)) {
            one <- analyze_lok07(
              datasets[[i]],
              specification,
              settings
            )
            
            one$dataset_id <- i
            one$comparison <- specification$label
            one$alpha <- alpha
            one$reject <- ifelse(
              one$ok & is.finite(one$p),
              one$p < alpha,
              NA
            )
            
            rows[[i]] <- one
            
            if (i == 1L ||
                i %% max(1L, length(datasets) %/% 100L) == 0L ||
                i == length(datasets)) {
              setProgress(
                value = i / length(datasets),
                detail = paste(i, "of", length(datasets))
              )
            }
          }
        }
      )
      
      details <- do.call(
        rbind,
        rows
      )
      
      valid <- details$ok & is.finite(details$p)
      completed <- sum(valid)
      
      average <- function(x) {
        x <- x[is.finite(x)]
        
        if (length(x)) {
          mean(x)
        } else {
          NA_real_
        }
      }
      
      rate <- if (completed) {
        mean(details$reject[valid])
      } else {
        NA_real_
      }
      
      summary <- data.frame(
        comparison = specification$label,
        repetitions = nrow(details),
        valid_fits = completed,
        failed_fits = sum(!valid),
        
        mean_positive_weight_events = average(
          details$events_used
        ),
        
        mean_log_hr = average(
          details$estimate[valid]
        ),
        
        empirical_sd = if (completed > 1L) {
          sd(details$estimate[valid])
        } else {
          NA_real_
        },
        
        mean_se = average(
          details$se[valid]
        ),
        
        rejection_rate = rate,
        
        monte_carlo_se = if (completed) {
          sqrt(rate * (1 - rate) / completed)
        } else {
          NA_real_
        },
        
        stringsAsFactors = FALSE
      )
      
      list(
        analyzed_at = Sys.time(),
        method = "Lokhnygina_Helterbrand_2007",
        dataset_generated_at = run$bundle$generated_at,
        dataset_seed = run$bundle$seed,
        comparison = specification,
        settings = settings,
        summary = summary,
        details = details,
        session_info = sessionInfo()
      )
    })
    
    if (!result$ok) {
      showNotification(
        result$message,
        type = "error",
        duration = NULL
      )
      
      return()
    }
    
    lok07_result(result$value)
    
    
    # ========================================================================
    # 26 | LOK07: SAVE ANALYSIS UNDER THE DATASET-RUN DIRECTORY
    # ========================================================================
    
    save_result <- safe_state({
      run <- dataset_run()
      
      if (is.null(run$directory)) {
        run$directory <- new_run_directory(
          output_root(),
          prefix = "run"
        )
        
        saveRDS(
          run$bundle,
          file.path(
            run$directory,
            "datasets.rds"
          )
        )
        
        dataset_run(run)
      }
      
      directory <- new_run_directory(
        file.path(
          run$directory,
          "analyses"
        ),
        prefix = "lok07"
      )
      
      saveRDS(
        result$value,
        file.path(
          directory,
          "analysis.rds"
        )
      )
      
      write.csv(
        result$value$summary,
        file.path(
          directory,
          "summary.csv"
        ),
        row.names = FALSE
      )
      
      directory
    })
    
    # Updating dataset_run during a save retry can invalidate displayed results;
    # restore this completed analysis explicitly.
    lok07_result(result$value)
    
    if (save_result$ok) {
      lok07_message(paste0(
        "Lok07 analysis complete.\nSaved to:\n",
        save_result$value
      ))
      
    } else {
      lok07_message(paste0(
        "Analysis retained in memory.\nSaving failed: ",
        save_result$message
      ))
    }
  })
  
  
  # ==========================================================================
  # 27 | DISPLAY: LOK07 RESULTS
  # ==========================================================================
  
  output$lok07_status <- renderText({
    lok07_message()
  })
  
  output$lok07_summary <- renderTable({
    result <- lok07_result()
    req(result)
    
    result$summary
  }, digits = 4)
  
  output$lok07_details <- renderTable({
    result <- lok07_result()
    req(result)
    
    head(
      result$details,
      100
    )
  }, digits = 4)
  
}

server
