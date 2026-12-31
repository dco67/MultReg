library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(GGally)
library(DT)
library(lmtest)
library(rhandsontable)
library(car)
library(moments)
library(gt)
library(olsrr)
library(relaimpo)
library(haven)

generate_predictor_structure <- function(n_vars, path_max) {
  if (n_vars <= 1) {
    return(data.frame(
      from = character(0),
      to = character(0),
      coefficient = numeric(0)
    ))
  }

  variables <- paste0("X", seq_len(n_vars))
  paths <- list()
  path_id <- 1L

  for (j in 2:n_vars) {
    possible_parents <- seq_len(j - 1)

    # Chaque variable reçoit au plus deux prédécesseurs.
    n_parents <- sample(
      1:min(2, length(possible_parents)),
      size = 1
    )

    # Pour éviter une structure complètement déconnectée,
    # X2 reçoit toujours au moins un prédécesseur.
    if (j == 2) {
      n_parents <- 1
    }

    if (n_parents > 0) {
      parents <- sample(
        possible_parents,
        size = n_parents,
        replace = FALSE
      )

      coefficients <- runif(
        n_parents,
        min = -path_max,
        max = path_max
      )

      paths[[path_id]] <- data.frame(
        from = variables[parents],
        to = variables[j],
        coefficient = coefficients,
        stringsAsFactors = FALSE
      )

      path_id <- path_id + 1L
    }
  }

  if (length(paths) == 0) {
    return(data.frame(
      from = character(0),
      to = character(0),
      coefficient = numeric(0)
    ))
  }

  do.call(rbind, paths)
}

calculate_true_effects <- function(structure, betas) {
  p <- length(betas)
  variables <- paste0("X", seq_len(p))

  names(betas) <- variables

  # Au départ, l'effet total contient l'effet direct sur Y
  total_effects <- betas

  # On remonte la structure de la dernière variable vers la première.
  # Comme les flèches vont toujours d'un X antérieur vers un X ultérieur,
  # les effets totaux des descendants sont déjà connus.
  for (i in rev(seq_len(p))) {
    variable_i <- variables[i]

    outgoing_paths <- structure[
      structure$from == variable_i, ,
      drop = FALSE
    ]

    if (nrow(outgoing_paths) > 0) {
      for (k in seq_len(nrow(outgoing_paths))) {
        child <- outgoing_paths$to[k]
        path_coef <- outgoing_paths$coefficient[k]

        total_effects[variable_i] <-
          total_effects[variable_i] +
          path_coef * total_effects[child]
      }
    }
  }

  indirect_effects <- total_effects - betas

  data.frame(
    Variable = variables,
    Effet_direct = as.numeric(betas),
    Effet_indirect = as.numeric(indirect_effects),
    Effet_total = as.numeric(total_effects),
    row.names = NULL,
    check.names = FALSE
  )
}

# Palette centralisée pour les repères visuels des graphiques diagnostiques
pal_multreg <- c(
  repere = "#D55E00", # lignes de seuil/repère (RESET, normalité, etc.)
  neutre = "grey50"   # ligne de référence à zéro
)

ui <- page_navbar(
  title = "Analyse de Régression Linéaire Multiple",
  theme = bs_theme(bootswatch = "flatly"),
  fillable = FALSE,
  header = tagList(
    tags$head(
      tags$script(src = "https://cdnjs.cloudflare.com/ajax/libs/mathjax/2.7.7/MathJax.js?config=TeX-AMS-MML_HTMLorMML"),
      tags$script(
        type = "text/x-mathjax-config",
        "MathJax.Hub.Config({
        tex2jax: {
          inlineMath: [['$','$']],
          displayMath: [['$$','$$']],
          processEscapes: true,
          processEnvironments: true
        }
      });"
      )
    ),
    tags$script(
      type = "module",
      HTML("
    import mermaid from 'https://cdn.jsdelivr.net/npm/mermaid@11/dist/mermaid.esm.min.mjs';

    mermaid.initialize({
      startOnLoad: false,
      theme: 'default',
      flowchart: {
        useMaxWidth: true,
        htmlLabels: true,
        curve: 'basis'
      }
    });

    window.renderMermaid = async function() {
      const elements = document.querySelectorAll('.mermaid-dynamic');

      for (const element of elements) {
        const code = element.getAttribute('data-mermaid');

        if (!code) continue;

        try {
          const id = 'mermaid-' +
            Date.now() + '-' +
            Math.random().toString(36).substring(2, 9);

          const result = await mermaid.render(id, code);
          element.innerHTML = result.svg;
        } catch (error) {
          console.error('Erreur Mermaid :', error);
        }
      }
    };

    $(document).on('shiny:value', function(event) {
      if (event.name === 'predictor_structure_mermaid') {
        setTimeout(window.renderMermaid, 50);
      }
    });
  ")
    ),
    tags$style(HTML("
  /* Les onglets doivent prendre la hauteur naturelle de leur contenu */
  .tab-content {
    overflow: visible !important;
    height: auto !important;
    max-height: none !important;
  }

  .tab-pane {
    overflow: visible !important;
    height: auto !important;
    max-height: none !important;
  }

  .tab-pane.active {
    overflow: visible !important;
    height: auto !important;
  }
")),
  ),

  # Corps principal avec navset_card_tab

  nav_panel(
    "Introduction",
    card(
      card_header("Régression linéaire multiple"),
      HTML("
    <h4>À quoi sert la régression multiple ?</h4>

    <p>
      La régression linéaire multiple permet d'étudier la relation entre
      une variable dépendante quantitative et plusieurs variables
      indépendantes considérées simultanément.
    </p>

    <p>
      Elle permet notamment d'estimer l'association propre de chaque
      prédicteur avec la variable dépendante, toutes les autres variables
      du modèle étant maintenues constantes.
    </p>

    <h4>Le modèle</h4>

    <p>
      Le modèle de régression multiple s'écrit :
    </p>

    $$Y = \\beta_0 + \\beta_1X_1 + \\beta_2X_2 + \\cdots + \\beta_kX_k + \\varepsilon$$

    <p>
      Chaque coefficient $\\beta_j$ représente le changement attendu de
      $Y$ associé à une augmentation d'une unité de $X_j$, lorsque les
      autres prédicteurs du modèle sont maintenus constants.
    </p>

    <h4>Ce que vous pouvez explorer</h4>

    <ul>
      <li>
        <strong>Données :</strong> examiner les données, les statistiques
        descriptives et les relations entre les variables.
      </li>
      <li>
        <strong>Analyse :</strong> estimer le modèle et interpréter les
        coefficients, le $R^2$, le $R^2$ ajusté et le test global.
      </li>
      <li>
        <strong>Contribution des prédicteurs :</strong> comparer les
        coefficients standardisés, les corrélations partielles et
        semi-partielles ainsi que l'importance relative.
      </li>
      <li>
        <strong>Diagnostics :</strong> examiner la linéarité,
        l'homoscédasticité, la normalité des résidus, la colinéarité et
        les observations potentiellement influentes.
      </li>
    </ul>

    <h4>Deux façons de travailler</h4>

    <p>
      Vous pouvez générer des données simulées en choisissant la taille
      de l'échantillon, le nombre de prédicteurs, leurs coefficients et
      le niveau de bruit. Vous pouvez également importer vos propres
      données et sélectionner la variable dépendante et les prédicteurs
      à analyser.
    </p>

    <div class='alert alert-info' style='margin-top: 1rem;'>
      <strong>Conseil :</strong>
      commencez par examiner les données et les relations entre les
      variables, estimez ensuite le modèle, puis terminez par les
      diagnostics. L'interprétation d'une régression ne se limite pas
      aux valeurs p.
    </div>
  ")
    )
  ),
  nav_panel(
    "Données",
    layout_sidebar(
      sidebar = sidebar(
        width = 350,
        card(
          fill = FALSE,
          card_header("Générer les données"),
          layout_columns(
            col_widths = c(6, 6),
            numericInput(
              "n_obs",
              "n",
              value = 100,
              min = 30,
              max = 1000
            ),
            numericInput(
              "n_vars",
              "p (#VI)",
              value = 3,
              min = 1,
              max = 10
            )
          ),
          card(
            fill = FALSE,
            card_header("Effets directs sur Y"),
            rHandsontableOutput("coef_table")
          ),
          conditionalPanel(
            condition = "input.n_vars > 1",
            sliderInput(
              "path_max",
              "Amplitude maximale des relations entre VI",
              min = 0,
              max = 1,
              value = 0.7,
              step = 0.05
            ),
            helpText(
              "Les coefficients structurels entre variables indépendantes ",
              "sont générés aléatoirement dans l'amplitude choisie. ",
              "Certaines relations peuvent être faibles ou pratiquement nulles."
            )
          ),
          numericInput(
            "noise_sd",
            "Écart-type du bruit",
            value = 1,
            min = 0,
            max = 5,
            step = 0.1
          ),
          actionButton(
            "generate_data",
            "Générer les données",
            class = "btn-success w-100"
          ),
          uiOutput("download_button")
        ),
        card(
          fill = FALSE,
          card_header("Importer des données"),
          fileInput(
            "file",
            "Fichier (CSV, SPSS, STATA)",
            accept = c(".csv", ".sav", ".dta")
          )
        ),
        actionButton(
          "reset_app",
          "Réinitialiser l'Application",
          class = "btn-warning mb-3 w-100"
        )
      ),
      navset_card_tab(
        nav_panel(
          "Affichage des Données",
          DTOutput("data_table")
        ),
        nav_panel(
          "Statistiques Descriptives",
          navset_card_tab(
            nav_panel(
              "Résumé",
              card(
                fill = FALSE,
                card_header("Statistiques Descriptives"),
                gt_output("desc_stats_table")
              )
            ),
            nav_panel(
              "Relations",
              card(
                fill = FALSE,
                card_header("Relations entre Variables"),
                plotOutput("scatter_matrix", height = "800px")
              )
            ),
            nav_panel(
              "Structure",
              card(
                fill = FALSE,
                card_header("Structure entre les variables indépendantes"),
                uiOutput("predictor_structure_mermaid"),
                uiOutput("predictor_structure_display"),
                uiOutput("true_effects_display")
              )
            )
          )
        )
      )
    )
  ),
  nav_panel(
    "Analyse",
    layout_sidebar(
      sidebar = sidebar(
        width = 300,
        card(
          fill = FALSE,
          card_header("Modèle analysé"),
          selectInput(
            "dependent",
            "Variable dépendante",
            choices = NULL
          ),
          checkboxGroupInput(
            "independent",
            "Variables indépendantes",
            choices = NULL
          ),
          helpText(
            "Modifiez la sélection pour comparer différents modèles ",
            "sans générer de nouvelles données."
          )
        )
      ),
      navset_tab(
        nav_panel(
          "Modèle Complet",
          uiOutput("full_model_summary"),
          uiOutput("full_model_anova"),
          helpText(
            "Les sommes des carrés de Type I sont séquentielles : chaque prédicteur ",
            "est évalué après ceux qui le précèdent dans le modèle. Lorsque les ",
            "prédicteurs sont corrélés, les résultats peuvent donc dépendre de leur ",
            "ordre d'entrée."
          )
        ),
        nav_panel(
          "Régression hiérarchique",
          card(
            fill = FALSE,
            card_header("Ordre d'entrée des prédicteurs"),
            selectizeInput(
              "hierarchical_order",
              "Ordre d'entrée",
              choices = NULL,
              multiple = TRUE,
              options = list(
                plugins = list("drag_drop", "remove_button")
              )
            ),
            helpText(
              "Faites glisser les variables pour modifier leur ordre d'entrée. ",
              "Chaque étape ajoute un prédicteur au modèle précédent."
            )
          ),
          card(
            fill = FALSE,
            card_header("Résultats de la régression hiérarchique"),
            radioButtons(
              "hierarchical_view",
              "Afficher",
              choices = c(
                "Résumé des étapes" = "summary",
                "Coefficients par modèle" = "coefficients"
              ),
              selected = "summary",
              inline = TRUE
            ),
            conditionalPanel(
              condition = "input.hierarchical_view == 'summary'",
              tableOutput("stepwise_summary")
            ),
            helpText(
              "R² indique la proportion cumulative de variance expliquée. ",
              "ΔR² indique le gain associé à l'ajout du prédicteur à cette étape. ",
              "Le test F de changement évalue si ce gain est statistiquement détectable ",
              "par rapport au modèle précédent."
            ),
            conditionalPanel(
              condition = "input.hierarchical_view == 'coefficients'",
              selectInput(
                "hierarchical_model_selected",
                "Modèle affiché",
                choices = NULL
              ),
              DTOutput("stepwise_table")
            )
          )
        ),
        nav_panel(
          "Évolution des coefficients",
          card(
            fill = FALSE,
            card_header("Évolution des coefficients selon l'ordre d'entrée"),
            plotOutput(
              "models_comparison",
              height = "520px"
            ),
            helpText(
              "Chaque trajectoire montre comment le coefficient d'un prédicteur ",
              "évolue lorsque de nouvelles variables sont ajoutées au modèle. ",
              "Une variation importante indique que les prédicteurs partagent ",
              "une partie de l'information associée à Y."
            )
          )
        )
      )
    )
  ),
  nav_panel(
    "Diagnostics",
    navset_card_tab(
      nav_panel(
        "Colinéarité",
        card(
          fill = FALSE,
          card_header("Diagnostic de colinéarité"),
          uiOutput("collinearity_decomposition")
        )
      ),
      nav_panel(
        "Postulats",
        navset_card_tab(
          nav_panel(
            "Normalité",
            layout_columns(
              col_widths = c(5, 7),
              card(
                fill = FALSE,
                card_header("Normalité des résidus"),
                uiOutput("normality_tests")
              ),
              card(
                fill = FALSE,
                card_header("Diagramme quantile-quantile"),
                plotOutput("normality_qqplot", height = "400px")
              )
            )
          ),
          nav_panel(
            "Homoscédasticité",
            layout_columns(
              col_widths = c(5, 7),
              card(
                fill = FALSE,
                card_header("Homoscédasticité des résidus"),
                uiOutput("hetero_tests")
              ),
              card(
                fill = FALSE,
                card_header("Résidus selon les valeurs ajustées"),
                plotOutput("hetero_plot", height = "400px")
              )
            )
          ),
          nav_panel(
            "Linéarité",
            layout_columns(
              col_widths = c(5, 7),
              card(
                fill = FALSE,
                card_header("Linéarité du modèle"),
                uiOutput("linearity_tests")
              ),
              card(
                fill = FALSE,
                card_header("Résidus selon les valeurs ajustées"),
                plotOutput("linearity_plot", height = "400px")
              )
            )
          )
        )
      ),
      nav_panel(
        "Points Influents",
        navset_card_tab(
          nav_panel(
            "Résumé",
            card(
              fill = FALSE,
              card_header("Observations potentiellement influentes"),
              uiOutput("influence_summary"),
              DTOutput("influence_measures")
            )
          ),
          nav_panel(
            "Graphiques",
            layout_columns(
              col_widths = c(6, 6),
              card(
                fill = FALSE,
                card_header("Distance de Cook"),
                plotOutput("cook_plot", height = "400px")
              ),
              card(
                fill = FALSE,
                card_header("Effet de levier"),
                plotOutput("leverage_plot", height = "400px")
              )
            )
          )
        )
      ),
      nav_panel(
        "Cas multivariés",
        layout_columns(
          col_widths = c(5, 7),
          card(
            fill = FALSE,
            card_header("Distances de Mahalanobis"),
            uiOutput("mahalanobis_results")
          ),
          card(
            fill = FALSE,
            card_header("Configurations inhabituelles des prédicteurs"),
            plotOutput("mahalanobis_plot", height = "400px")
          )
        )
      )
    )
  ),
  # Lien vers le manuel
  nav_spacer(),
  nav_item(tags$head(tags$style(HTML("
  a.lien-manuel { display: inline-block; padding: 8px 20px !important; border: 2px solid #0d6efd !important; border-radius: 8px !important;
    background: #fff !important; color: #0a58ca !important; font-size: 19px; font-weight: 600; line-height: 1.4; white-space: nowrap; text-decoration: none; }
  a.lien-manuel:hover, a.lien-manuel:focus { background: #0d6efd !important; color: #fff !important; }
  @media (max-width: 600px) { a.lien-manuel { padding: 6px 9px !important; font-size: 16px; } }
  li:has(> a.lien-manuel), .nav-item:has(> a.lien-manuel) { margin-left: auto; }
  .navbar a.lien-manuel, .nav a.lien-manuel { padding: 4px 14px !important; font-size: 18px; }
"))),
    tags$a("📖 Manuel", class = "lien-manuel", target = "_blank", rel = "noopener",
      title = "Ouvrir le manuel : Régression linéaire multiple",
      href = "https://dcstats.org/MultReg/"))

)

server <- function(input, output, session) {
  # Valeurs réactives
  data_rv <- reactiveVal(NULL)
  true_coefs <- reactiveVal(NULL)
  predictor_structure <- reactiveVal(NULL)
  model <- reactiveVal(NULL)
  hierarchical_models <- reactiveVal(NULL)
  true_effects <- reactiveVal(NULL)

  observeEvent(input$reset_app, {
    updateNumericInput(session, "n_obs", value = 100)
    updateNumericInput(session, "n_vars", value = 3)
    updateNumericInput(session, "noise_sd", value = 1)

    data_rv(NULL)
    true_coefs(NULL)
    predictor_structure(NULL)
    model(NULL)
    hierarchical_models(NULL)
    true_effects(NULL)

    updateSelectInput(session, "dependent", choices = NULL)
    updateCheckboxGroupInput(session, "independent", choices = NULL)

    if (!is.null(input$file)) {
      session$resetFileInput("file")
    }

    showNotification(
      "L'application a été réinitialisée",
      type = "message"
    )
  })

  # Table des coefficients interactive
  output$coef_table <- renderRHandsontable({
    req(input$n_vars)
    df <- data.frame(
      Variable = paste0("X", 1:input$n_vars),
      Coefficient = rep(0.4, input$n_vars)
    )
    rhandsontable(df, rowHeaders = NULL) %>%
      hot_col("Variable", readOnly = TRUE) %>%
      hot_col("Coefficient", type = "numeric", format = "0.00") %>%
      hot_validate_numeric(cols = "Coefficient", min = NULL, max = NULL) # Permettre les valeurs négatives
  })

  # Générer des données synthétiques
  observeEvent(input$generate_data, {
    req(
      input$n_vars,
      input$n_obs,
      input$coef_table,
      input$path_max
    )

    n <- input$n_obs
    p <- input$n_vars

    # ------------------------------------------------------------
    # 1. Générer la structure entre les variables indépendantes
    # ------------------------------------------------------------

    structure <- generate_predictor_structure(
      n_vars = p,
      path_max = input$path_max
    )

    predictor_structure(structure)

    # ------------------------------------------------------------
    # 2. Générer les prédicteurs selon cette structure
    # ------------------------------------------------------------

    X <- matrix(
      0,
      nrow = n,
      ncol = p
    )

    colnames(X) <- paste0("X", seq_len(p))

    # X1 est exogène
    X[, 1] <- rnorm(n)

    # Les variables suivantes peuvent dépendre de variables antérieures
    if (p > 1) {
      for (j in 2:p) {
        variable_j <- paste0("X", j)

        # Innovation propre à Xj
        x_j <- rnorm(n)

        # Relations structurelles qui aboutissent à Xj
        paths_j <- structure[
          structure$to == variable_j, ,
          drop = FALSE
        ]

        if (nrow(paths_j) > 0) {
          for (k in seq_len(nrow(paths_j))) {
            parent_name <- paths_j$from[k]
            coefficient <- paths_j$coefficient[k]

            x_j <- x_j +
              coefficient * X[, parent_name]
          }
        }

        X[, j] <- x_j
      }
    }

    # ------------------------------------------------------------
    # 3. Récupérer les effets directs des X sur Y
    # ------------------------------------------------------------

    coef_data <- hot_to_r(input$coef_table)

    betas <- coef_data$Coefficient
    names(betas) <- paste0("X", seq_len(p))

    effects <- calculate_true_effects(
      structure = structure,
      betas = betas
    )

    true_effects(effects)

    # ------------------------------------------------------------
    # 4. Générer Y
    # ------------------------------------------------------------

    y <- as.vector(
      X %*% betas +
        rnorm(n, sd = input$noise_sd)
    )

    # ------------------------------------------------------------
    # 5. Construire et stocker les données
    # ------------------------------------------------------------

    df <- data.frame(
      Y = y,
      X,
      check.names = FALSE
    )

    data_rv(df)

    # Intercept théorique = 0
    true_coefs(c(0, betas))

    # ------------------------------------------------------------
    # 6. Mettre à jour les sélecteurs
    # ------------------------------------------------------------

    updateSelectInput(
      session,
      "dependent",
      choices = names(df),
      selected = "Y"
    )

    updateCheckboxGroupInput(
      session,
      "independent",
      choices = names(df)[-1],
      selected = names(df)[-1]
    )
  })

  observeEvent(input$independent, {
    vars <- input$independent

    if (is.null(vars) || length(vars) == 0) {
      updateSelectizeInput(
        session,
        "hierarchical_order",
        choices = character(0),
        selected = character(0),
        server = TRUE
      )
      return()
    }

    current <- isolate(input$hierarchical_order)

    # Conserver l'ordre déjà choisi lorsque c'est possible
    selected <- current[current %in% vars]

    # Ajouter à la fin les nouvelles variables
    selected <- c(
      selected,
      setdiff(vars, selected)
    )

    updateSelectizeInput(
      session,
      "hierarchical_order",
      choices = vars,
      selected = selected,
      server = TRUE
    )
  })

  # Modèles de régression hiérarchique
  observe({
    req(
      data_rv(),
      input$dependent,
      input$hierarchical_order
    )

    vars <- input$hierarchical_order

    if (length(vars) == 0) {
      hierarchical_models(NULL)
      return()
    }

    models <- vector(
      mode = "list",
      length = length(vars)
    )

    for (i in seq_along(vars)) {
      vars_i <- vars[seq_len(i)]

      formula_i <- reformulate(
        termlabels = vars_i,
        response = input$dependent
      )

      models[[i]] <- lm(
        formula_i,
        data = data_rv()
      )
    }

    names(models) <- paste0(
      "Modèle ",
      seq_along(models)
    )

    hierarchical_models(models)
  })

  observe({
    mods <- hierarchical_models()
    req(mods)

    model_names <- names(mods)

    current <- isolate(input$hierarchical_model_selected)

    selected <- if (!is.null(current) && current %in% model_names) {
      current
    } else {
      tail(model_names, 1)
    }

    updateSelectInput(
      session,
      "hierarchical_model_selected",
      choices = model_names,
      selected = selected
    )
  })

  # Gestion du fichier importé
  observeEvent(input$file, {
    # Obtenir l'extension du fichier
    file_ext <- tools::file_ext(input$file$name)

    # Lire le fichier selon son extension
    df <- switch(file_ext,
      "csv" = read.csv(input$file$datapath),
      "sav" = haven::read_sav(input$file$datapath),
      "dta" = haven::read_dta(input$file$datapath),
      NULL
    )

    if (is.null(df)) {
      showNotification(
        "Format de fichier non supporté. Utilisez CSV, SPSS (.sav) ou STATA (.dta)",
        type = "error"
      )
      return()
    }

    # Convertir les variables labellisées en facteurs si nécessaire
    df <- as.data.frame(lapply(df, function(x) {
      if (inherits(x, "haven_labelled")) {
        if (length(attr(x, "labels")) > 0) {
          return(as_factor(x))
        } else {
          return(as.numeric(x))
        }
      }
      return(x)
    }))

    data_rv(df)
    true_coefs(NULL)
    predictor_structure(NULL)
    true_effects(NULL)

    # Mettre à jour les sélections de variables
    updateSelectInput(session, "dependent",
      choices = names(df),
      selected = names(df)[1]
    )

    updateCheckboxGroupInput(session, "independent",
      choices = names(df)[-1],
      selected = names(df)[-1]
    )

    # Message de confirmation
    showNotification(
      sprintf("Fichier %s chargé avec succès", input$file$name),
      type = "message"
    )
  })

  # Affichage du tableau de données
  output$data_table <- renderDT({
    req(data_rv())
    datatable(data_rv(),
      options = list(pageLength = 10)
    ) %>%
      formatRound(columns = 1:ncol(data_rv()), digits = 3)
  })

  output$desc_stats_table <- render_gt({
    req(data_rv(), input$dependent, input$independent)

    # Sélectionner toutes les variables d'intérêt
    vars_of_interest <- c(input$dependent, input$independent)
    data_subset <- data_rv()[, vars_of_interest]

    # Calculer les statistiques pour chaque variable
    stats_df <- lapply(data_subset, function(x) {
      # Calculer les quantiles séparément et les nommer explicitement
      quants <- quantile(x, probs = c(0.25, 0.75))
      names(quants) <- NULL # Supprimer les noms automatiques
      q1 <- quants[1]
      q3 <- quants[2]

      stats <- c(
        Moyenne = mean(x),
        Ecart_type = sd(x),
        Mediane = median(x),
        Minimum = min(x),
        Maximum = max(x),
        Q1 = q1,
        Q3 = q3,
        Asymetrie = moments::skewness(x),
        Voussure = moments::kurtosis(x)
      )
      return(stats)
    }) %>%
      do.call(rbind, .) %>%
      as.data.frame()

    # Ajouter les noms de variables comme première colonne
    stats_df$Variable <- rownames(stats_df)
    stats_df <- stats_df[, c("Variable", setdiff(names(stats_df), "Variable"))]

    # Créer le tableau GT
    gt(stats_df) %>%
      tab_header(
        title = "Statistiques Descriptives",
        subtitle = "Par Variable"
      ) %>%
      fmt_number(
        columns = c(
          "Moyenne", "Ecart_type", "Mediane", "Minimum",
          "Maximum", "Q1", "Q3"
        ),
        decimals = 3
      ) %>%
      fmt_number(
        columns = c("Asymetrie", "Voussure"),
        decimals = 2
      ) %>%
      cols_label(
        Moyenne = "Moyenne",
        Ecart_type = "Écart-type",
        Mediane = "Médiane",
        Minimum = "Minimum",
        Maximum = "Maximum",
        Q1 = "1er Quartile",
        Q3 = "3ème Quartile",
        Asymetrie = "Asymétrie",
        Voussure = "Voussure"
      ) %>%
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_column_labels()
      ) %>%
      tab_source_note(
        source_note = md("*Asymétrie : Une valeur proche de 0 indique une distribution symétrique*")
      ) %>%
      tab_source_note(
        source_note = md("*Voussure : Une valeur proche de 3 indique une distribution mésokurtique*")
      ) %>%
      opt_row_striping() %>%
      tab_options(
        table.width = pct(100),
        heading.title.font.size = "large",
        heading.subtitle.font.size = "medium",
        column_labels.font.weight = "bold"
      )
  })

  # Modèle complet — mise à jour automatique
  observe({
    req(
      data_rv(),
      input$dependent,
      input$independent
    )

    if (length(input$independent) == 0) {
      model(NULL)
      return()
    }

    formula <- reformulate(
      termlabels = input$independent,
      response = input$dependent
    )

    model(
      lm(
        formula,
        data = data_rv()
      )
    )
  })


  output$predictor_structure_mermaid <- renderUI({
    structure <- predictor_structure()
    req(structure)

    # Récupérer toutes les variables présentes dans les données simulées
    req(data_rv())

    variables <- names(data_rv())[-1]

    # Déclaration des nœuds
    node_lines <- paste0(
      variables,
      '["',
      variables,
      '"]'
    )

    # Déclaration des relations
    if (nrow(structure) > 0) {
      edge_lines <- vapply(
        seq_len(nrow(structure)),
        function(i) {
          coefficient <- sprintf(
            "%.2f",
            structure$coefficient[i]
          )

          paste0(
            structure$from[i],
            ' -->|"',
            coefficient,
            '"| ',
            structure$to[i]
          )
        },
        character(1)
      )
    } else {
      edge_lines <- character(0)
    }

    mermaid_code <- paste(
      c(
        "flowchart LR",
        node_lines,
        edge_lines
      ),
      collapse = "\n"
    )

    tags$div(
      style = paste(
        "width: 100%;",
        "padding: 15px 10px;",
        "text-align: center;"
      ),
      tags$div(
        class = "mermaid-dynamic",
        `data-mermaid` = mermaid_code
      )
    )
  })

  output$predictor_structure_display <- renderUI({
    structure <- predictor_structure()

    req(structure)

    if (nrow(structure) == 0) {
      return(
        div(
          class = "alert alert-secondary",
          "Aucune relation structurelle entre les variables indépendantes."
        )
      )
    }

    tags$div(
      tags$p(
        "Relations utilisées pour générer les variables indépendantes :"
      ),
      tags$table(
        class = "table table-sm table-striped",
        tags$thead(
          tags$tr(
            tags$th("Variable d'origine"),
            tags$th("Variable dépendante"),
            tags$th("Coefficient")
          )
        ),
        tags$tbody(
          lapply(seq_len(nrow(structure)), function(i) {
            tags$tr(
              tags$td(structure$from[i]),
              tags$td(structure$to[i]),
              tags$td(sprintf("%.3f", structure$coefficient[i]))
            )
          })
        )
      )
    )
  })

    output$full_model_summary <- renderUI({
    req(model())

    mod <- model()

    # Prédicteurs déjà codés numériquement (indicatrices comprises pour les facteurs)
    X <- model.matrix(mod)[, -1, drop = FALSE]
    y <- model.frame(mod)[, 1]
    n <- nrow(X)
    p <- ncol(X)

    # Coefficients standardisés (robuste aux prédicteurs catégoriels codés en indicatrices)
    b <- coef(mod)[-1]
    std_coef <- as.numeric(b * apply(X, 2, sd) / sd(y))

    # Corrélations partielles et semi-partielles
    partial_corr <- numeric(p)
    semi_partial_corr <- numeric(p)

    if (p == 1) {
      partial_corr[1] <- semi_partial_corr[1] <- cor(y, X[, 1])
    } else {
      for (i in seq_len(p)) {
        X_minus_i <- X[, -i, drop = FALSE]

        res_y <- residuals(lm(y ~ X_minus_i))
        res_x <- residuals(lm(X[, i] ~ X_minus_i))

        partial_corr[i] <- cor(res_y, res_x)
        semi_partial_corr[i] <- cor(y, res_x)
      }
    }

    # Importance relative (LMG)
    rel_imp <- calc.relimp(mod, type = "lmg", rela = TRUE)
    rel_imp_values <- rel_imp$lmg * 100

    coef_summary <- summary(mod)$coefficients
    model_df <- data.frame(
      Variable = rownames(coef_summary),
      Coefficient = coef_summary[, "Estimate"],
      Beta = c(NA, std_coef),
      Erreur_Std = coef_summary[, "Std. Error"],
      T = coef_summary[, "t value"],
      P = coef_summary[, "Pr(>|t|)"],
      Corr_Partielle = c(NA, partial_corr),
      Corr_Semi_Part = c(NA, semi_partial_corr),
      Importance = c(NA, rel_imp_values)
    )

    tbl <- model_df %>%
      gt() %>%
      tab_header(
        title = "Résultats de la Régression",
        subtitle = paste(
          "R² =",
          round(summary(mod)$r.squared, 3),
          "| R² Ajusté =",
          round(summary(mod)$adj.r.squared, 3)
        )
      ) %>%
      fmt_number(
        columns = c(
          "Coefficient", "Beta", "Erreur_Std", "T",
          "Corr_Partielle", "Corr_Semi_Part", "Importance"
        ),
        decimals = 3
      ) %>%
      fmt_number(
        columns = c("P"),
        decimals = 4
      ) %>%
      cols_label(
        Variable = "Variable",
        Coefficient = "Coefficient",
        Beta = "Beta",
        Erreur_Std = "Erreur Std",
        T = "T",
        P = "P",
        Corr_Partielle = "Corr. Partielle",
        Corr_Semi_Part = "Corr. Semi-Part",
        Importance = "Importance (%)"
      ) %>%
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_column_labels()
      ) %>%
      fmt_missing(
        columns = everything(),
        missing_text = "—"
      ) %>%
      tab_source_note(
        source_note = md("* p<0,05, ** p<0,01, *** p<0,001")
      )

    tbl <- tbl %>%
      text_transform(
        locations = cells_body(columns = "P"),
        fn = function(x) {
          ifelse(as.numeric(x) < 0.001, "< 0.001***",
            ifelse(as.numeric(x) < 0.01, sprintf("%.4f**", as.numeric(x)),
              ifelse(as.numeric(x) < 0.05, sprintf("%.4f*", as.numeric(x)),
                sprintf("%.4f", as.numeric(x))
              )
            )
          )
        }
      )

    HTML(as.character(gt::as_raw_html(tbl)))
  })

  output$full_model_anova <- renderUI({
    req(model())
    anova_df <- as.data.frame(anova(model()))
    anova_df$Source <- rownames(anova_df)
    rownames(anova_df) <- NULL

    anova_df <- anova_df[, c("Source", "Df", "Sum Sq", "Mean Sq", "F value", "Pr(>F)")]

    gt_tbl <- gt(anova_df) %>%
      tab_header(
        title = "Analyse de la variance",
        subtitle = "Sommes des carrés séquentielles (Type I)"
      ) %>%
      fmt_number(
        columns = c("Sum Sq", "Mean Sq", "F value"),
        decimals = 3
      ) %>%
      fmt_scientific(
        columns = "Pr(>F)",
        decimals = 3
      ) %>%
      cols_label(
        Source = "Source",
        Df = "ddl",
        "Sum Sq" = "Somme des Carrés",
        "Mean Sq" = "Carré Moyen",
        "F value" = "Valeur F",
        "Pr(>F)" = "Valeur p"
      ) %>%
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_column_labels()
      ) %>%
      tab_source_note(
        source_note = md("*p < 0,05, **p < 0,01, ***p < 0,001")
      )

    HTML(as.character(gt::as_raw_html(gt_tbl)))
  })

  # Matrice de nuages de points
  output$scatter_matrix <- renderPlot({
    req(data_rv(), input$independent, input$dependent)

    ggpairs(data_rv()[, c(input$dependent, input$independent)],
      title = "Matrice de Nuages de Points",
      upper = list(continuous = wrap("cor", size = 6)), # Augmente la taille des corrélations
      lower = list(continuous = wrap("points", alpha = 0.5)),
      diag = list(continuous = wrap("barDiag", bins = 30)),
      axisLabels = "show"
    ) +
      theme_bw() +
      theme(
        axis.text = element_text(size = 12), # Taille des valeurs des axes
        axis.title = element_text(size = 14), # Taille des titres des axes
        strip.text = element_text(size = 12), # Taille des noms de variables
        plot.title = element_text(size = 16), # Taille du titre principal
        panel.grid.major = element_blank(), # Supprime la grille majeure
        panel.grid.minor = element_blank() # Supprime la grille mineure
      )
  })

  # Graphique de points influents
  output$leverage_plot <- renderPlot({
    req(model())

    mod <- model()

    leverage <- hatvalues(mod)
    student_resid <- rstudent(mod)

    n <- nobs(mod)
    p <- length(coef(mod))

    df_plot <- data.frame(
      Levier = leverage,
      Residu_studentise = student_resid
    )

    ggplot(
      df_plot,
      aes(x = Levier, y = Residu_studentise)
    ) +
      geom_point(
        size = 2.3,
        alpha = 0.70
      ) +
      geom_hline(
        yintercept = 0,
        linetype = "solid",
        linewidth = 0.7
      ) +
      geom_hline(
        yintercept = c(-2, 2),
        linetype = "dashed",
        linewidth = 0.9
      ) +
      geom_vline(
        xintercept = 2 * p / n,
        linetype = "dashed",
        linewidth = 0.9
      ) +
      labs(
        x = "Effet de levier",
        y = "Résidu studentisé"
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 13)
      )
  })

  # Diagnostics de normalité
  output$normality_tests <- renderUI({
    req(model())

    res <- resid(model())
    n <- length(res)

    # Shapiro-Wilk accepte au maximum 5000 observations
    if (n >= 3 && n <= 5000) {
      sw <- shapiro.test(res)
      W <- unname(sw$statistic)
      p_value <- sw$p.value
    } else {
      W <- NA_real_
      p_value <- NA_real_
    }

    skew <- moments::skewness(res)
    kurt <- moments::kurtosis(res)

    stats_df <- data.frame(
      Mesure = c(
        "Shapiro-Wilk W",
        "p",
        "Asymétrie",
        "Kurtose"
      ),
      Valeur = c(
        W,
        p_value,
        skew,
        kurt
      )
    )

    stats_table <- stats_df %>%
      gt() %>%
      fmt_number(
        columns = Valeur,
        decimals = 3
      ) %>%
      cols_label(
        Mesure = "Mesure",
        Valeur = "Valeur"
      ) %>%
      opt_row_striping() %>%
      tab_options(
        table.width = pct(100)
      )

    if (is.na(p_value)) {
      interpretation <- tagList(
        strong("Lecture : "),
        "le test de Shapiro-Wilk n'est pas calculé pour cette taille d'échantillon. ",
        "Examinez principalement le diagramme quantile-quantile et les indices de forme."
      )
    } else if (p_value >= 0.05) {
      interpretation <- tagList(
        strong("Lecture : "),
        "le test de Shapiro-Wilk ne met pas en évidence d'écart statistiquement ",
        "significatif à la normalité des résidus (p = ",
        format.pval(p_value, digits = 3),
        ")."
      )
    } else {
      interpretation <- tagList(
        strong("Lecture : "),
        "le test de Shapiro-Wilk indique un écart statistiquement significatif ",
        "à la normalité des résidus (p ",
        if (p_value < 0.001) "< 0,001" else paste0("= ", round(p_value, 3)),
        "). Examinez le QQ-plot pour juger de la forme et de l'importance de cet écart."
      )
    }

    tagList(
      HTML(gt::as_raw_html(stats_table)),
      div(
        class = "alert alert-light",
        style = "margin-top: 1rem;",
        interpretation
      ),
      tags$small(
        "La normalité concerne les résidus du modèle, et non nécessairement ",
        "la variable dépendante ou les prédicteurs. Avec de grands échantillons, ",
        "un test formel peut détecter des écarts très faibles; le QQ-plot complète donc le diagnostic."
      )
    )
  })

  output$normality_qqplot <- renderPlot({
    req(model())

    res <- resid(model())

    ggplot(data.frame(residus = res), aes(sample = residus)) +
      stat_qq(size = 2, alpha = 0.70) +
      stat_qq_line(linewidth = 1) +
      labs(
        x = "Quantiles théoriques",
        y = "Quantiles observés"
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 13)
      )
  })

  # Tests d'hétéroscédasticité
  output$hetero_tests <- renderUI({
    req(model())

    bp <- lmtest::bptest(model())

    bp_stat <- unname(bp$statistic)
    bp_df <- unname(bp$parameter)
    bp_p <- bp$p.value

    test_df <- data.frame(
      Mesure = c(
        "Statistique BP",
        "Degrés de liberté",
        "p"
      ),
      Valeur = c(
        bp_stat,
        bp_df,
        bp_p
      )
    )

    test_table <- test_df %>%
      gt() %>%
      fmt_number(
        columns = Valeur,
        decimals = 3
      ) %>%
      cols_label(
        Mesure = "Breusch-Pagan",
        Valeur = "Valeur"
      ) %>%
      opt_row_striping() %>%
      tab_options(
        table.width = pct(100)
      )

    if (bp_p >= 0.05) {
      interpretation <- tagList(
        strong("Lecture : "),
        "le test de Breusch-Pagan ne met pas en évidence de variation ",
        "statistiquement significative de la variance des résidus (p = ",
        format.pval(bp_p, digits = 3),
        ")."
      )
    } else {
      interpretation <- tagList(
        strong("Lecture : "),
        "le test de Breusch-Pagan indique que la variance des résidus ",
        "n'est probablement pas constante (p ",
        if (bp_p < 0.001) {
          "< 0,001"
        } else {
          paste0("= ", round(bp_p, 3))
        },
        "). Examinez le graphique pour déterminer la forme de cette variation."
      )
    }

    tagList(
      HTML(gt::as_raw_html(test_table)),
      div(
        class = "alert alert-light",
        style = "margin-top: 1rem;",
        interpretation
      ),
      tags$small(
        "Sous l'homoscédasticité, la dispersion verticale des résidus devrait ",
        "demeurer approximativement constante sur l'ensemble des valeurs ajustées. ",
        "Le test formel et le graphique doivent être examinés conjointement."
      )
    )
  })

  output$hetero_plot <- renderPlot({
    req(model())

    df_plot <- data.frame(
      Ajustees = fitted(model()),
      Residus = resid(model())
    )

    ggplot(
      df_plot,
      aes(x = Ajustees, y = Residus)
    ) +
      geom_point(
        size = 2.3,
        alpha = 0.65
      ) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        linewidth = 0.8
      ) +
      geom_smooth(
        method = "loess",
        formula = y ~ x,
        se = FALSE,
        linewidth = 1
      ) +
      labs(
        x = "Valeurs ajustées",
        y = "Résidus"
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 13)
      )
  })

  # Tests de linéarité
  output$linearity_tests <- renderUI({
    req(model())

    reset <- lmtest::resettest(model())

    reset_stat <- unname(reset$statistic)
    reset_df1 <- unname(reset$parameter[1])
    reset_df2 <- unname(reset$parameter[2])
    reset_p <- reset$p.value

    test_df <- data.frame(
      Mesure = c(
        "Statistique F",
        "ddl numérateur",
        "ddl dénominateur",
        "p"
      ),
      Valeur = c(
        reset_stat,
        reset_df1,
        reset_df2,
        reset_p
      )
    )

    test_table <- test_df %>%
      gt() %>%
      fmt_number(
        columns = Valeur,
        decimals = 3
      ) %>%
      cols_label(
        Mesure = "RESET de Ramsey",
        Valeur = "Valeur"
      ) %>%
      opt_row_striping() %>%
      tab_options(
        table.width = pct(100)
      )

    if (reset_p >= 0.05) {
      interpretation <- tagList(
        strong("Lecture : "),
        "le test RESET ne met pas en évidence de défaut de spécification ",
        "détectable par l'ajout de termes non linéaires (p = ",
        format.pval(reset_p, digits = 3),
        ")."
      )
    } else {
      interpretation <- tagList(
        strong("Lecture : "),
        "le test RESET indique que la forme actuelle du modèle pourrait être ",
        "inadéquate (p ",
        if (reset_p < 0.001) {
          "< 0,001"
        } else {
          paste0("= ", round(reset_p, 3))
        },
        "). Examinez le graphique des résidus pour rechercher une structure systématique."
      )
    }

    tagList(
      HTML(gt::as_raw_html(test_table)),
      div(
        class = "alert alert-light",
        style = "margin-top: 1rem;",
        interpretation
      ),
      tags$small(
        "Le test RESET est un diagnostic général de spécification. ",
        "Un résultat significatif peut signaler une non-linéarité ou une autre ",
        "forme de mauvaise spécification; il n'identifie pas à lui seul sa cause."
      )
    )
  })

  # Graphique de linéarité
    output$linearity_plot <- renderPlot({
    req(model())

    df_plot <- data.frame(
      Ajustees = fitted(model()),
      Residus = resid(model())
    )

    ggplot(
      df_plot,
      aes(x = Ajustees, y = Residus)
    ) +
      geom_point(
        size = 2.3,
        alpha = 0.65
      ) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        linewidth = 0.8,
        color = pal_multreg["repere"]
      ) +
      geom_smooth(
        method = "loess",
        formula = y ~ x,
        se = FALSE,
        linewidth = 1
      ) +
      labs(
        x = "Valeurs ajustées",
        y = "Résidus"
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 13)
      )
  })

  # Mesures d'influence
  output$influence_measures <- renderDT({
    req(model())

    mod <- model()

    n <- nobs(mod)
    p <- length(coef(mod))

    cook <- cooks.distance(mod)
    leverage <- hatvalues(mod)
    stud_res <- rstudent(mod)

    infl_df <- data.frame(
      Observation = seq_len(n),
      Résidu_studentisé = stud_res,
      Levier = leverage,
      Cook = cook,
      À_examiner =
        abs(stud_res) > 2 |
          leverage > 2 * p / n |
          cook > 4 / n,
      check.names = FALSE
    )

    datatable(
      infl_df,
      rownames = FALSE,
      options = list(
        pageLength = 10,
        searching = FALSE,
        lengthChange = FALSE
      )
    ) %>%
      formatRound(
        columns = c(
          "Résidu_studentisé",
          "Levier",
          "Cook"
        ),
        digits = 3
      ) 
  })

  output$influence_summary <- renderUI({
    req(model())

    mod <- model()

    n <- nobs(mod)
    p <- length(coef(mod))

    cook <- cooks.distance(mod)
    leverage <- hatvalues(mod)
    stud_res <- rstudent(mod)

    flag_res <- abs(stud_res) > 2
    flag_lev <- leverage > 2 * p / n
    flag_cook <- cook > 4 / n

    flagged <- flag_res | flag_lev | flag_cook
    n_flagged <- sum(flagged, na.rm = TRUE)

    if (n_flagged == 0) {
      interpretation <- tagList(
        strong("Lecture : "),
        "aucune observation ne dépasse les repères utilisés pour les résidus ",
        "studentisés, le levier ou la distance de Cook."
      )
    } else {
      observations <- which(flagged)

      interpretation <- tagList(
        strong("Lecture : "),
        n_flagged,
        if (n_flagged == 1) {
          " observation mérite"
        } else {
          " observations méritent"
        },
        " une attention particulière : ",
        strong(paste(observations, collapse = ", ")),
        ". Un dépassement signale un cas à examiner, et non une observation à supprimer automatiquement."
      )
    }

    div(
      class = "alert alert-light",
      interpretation,
      tags$hr(),
      tags$small(
        strong("Résidu studentisé : "),
        "réponse inhabituelle conditionnellement au modèle (repère : |r| > 2).",
        tags$br(),
        strong("Levier : "),
        "configuration inhabituelle des prédicteurs (repère : 2p/n).",
        tags$br(),
        strong("Cook : "),
        "influence globale de l'observation sur l'ajustement (repère : 4/n)."
      )
    )
  })

  # Graphique de la distance de Cook
  output$cook_plot <- renderPlot({
    req(model())

    cook <- cooks.distance(model())
    n <- length(cook)

    ggplot(
      data.frame(
        Observation = seq_len(n),
        Cook = cook
      ),
      aes(x = Observation, y = Cook)
    ) +
      geom_point(size = 2.2, alpha = 0.7) +
      geom_hline(
        yintercept = 4 / n,
        linetype = "dashed",
        linewidth = 0.9
      ) +
      labs(
        x = "Observation",
        y = "Distance de Cook"
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 13)
      )
  })

  output$stepwise_summary <- renderTable(
    {
      mods <- hierarchical_models()
      req(mods)

      vars <- input$hierarchical_order
      req(vars)

      results <- lapply(seq_along(mods), function(i) {
        mod <- mods[[i]]
        sm <- summary(mod)

        r2 <- sm$r.squared
        adj_r2 <- sm$adj.r.squared

        if (i == 1) {
          delta_r2 <- r2
          f_change <- NA_real_
          p_change <- NA_real_
        } else {
          previous_mod <- mods[[i - 1]]

          delta_r2 <- r2 - summary(previous_mod)$r.squared

          comparison <- anova(previous_mod, mod)

          f_change <- comparison$F[2]
          p_change <- comparison$`Pr(>F)`[2]
        }

        data.frame(
          Modèle = paste0("M", i),
          `Prédicteur ajouté` = vars[i],
          `R²` = r2,
          `R² ajusté` = adj_r2,
          `ΔR²` = delta_r2,
          `F changement` = f_change,
          `p changement` = p_change,
          check.names = FALSE
        )
      })

      do.call(rbind, results)
    },
    digits = 3,
    striped = TRUE,
    bordered = TRUE
  )

  # Table détaillée des coefficients pour chaque étape
  output$stepwise_table <- renderDT({
    mods <- hierarchical_models()

    req(
      mods,
      input$hierarchical_model_selected
    )

    mod <- mods[[input$hierarchical_model_selected]]
    req(mod)

    sm <- summary(mod)
    coef_mat <- sm$coefficients

    coef_df <- data.frame(
      Variable = rownames(coef_mat),
      Coefficient = coef_mat[, "Estimate"],
      `Erreur-type` = coef_mat[, "Std. Error"],
      t = coef_mat[, "t value"],
      p = coef_mat[, "Pr(>|t|)"],
      check.names = FALSE,
      row.names = NULL
    )

    datatable(
      coef_df,
      rownames = FALSE,
      options = list(
        dom = "t",
        paging = FALSE,
        searching = FALSE,
        ordering = FALSE,
        autoWidth = TRUE
      )
    ) %>%
      formatRound(
        columns = c("Coefficient", "Erreur-type", "t"),
        digits = 3
      ) %>%
      formatSignif(
        columns = "p",
        digits = 3
      )
  })

  output$true_effects_display <- renderUI({
    effects <- true_effects()

    if (is.null(effects)) {
      return(
        div(
          class = "alert alert-secondary",
          "Les effets structurels vrais sont disponibles uniquement pour les données simulées."
        )
      )
    }

    tbl <- effects %>%
      gt() %>%
      tab_header(
        title = "Décomposition des effets sur Y",
        subtitle = "Effets définis par le modèle générateur"
      ) %>%
      fmt_number(
        columns = c(
          Effet_direct,
          Effet_indirect,
          Effet_total
        ),
        decimals = 3
      ) %>%
      cols_label(
        Variable = "Prédicteur",
        Effet_direct = "Effet direct vrai",
        Effet_indirect = "Effet indirect vrai",
        Effet_total = "Effet total vrai"
      ) %>%
      tab_style(
        style = cell_text(weight = "bold"),
        locations = cells_column_labels()
      ) %>%
      tab_source_note(
        source_note = md(
          "L'effet indirect correspond à la somme des effets transmis par les autres prédicteurs de la structure génératrice."
        )
      ) %>%
      tab_source_note(
        source_note = md(
          "Effet total = effet direct + effet indirect."
        )
      ) %>%
      opt_row_striping() %>%
      tab_options(
        table.width = pct(100),
        heading.title.font.size = "large",
        heading.subtitle.font.size = "medium"
      )

    HTML(as.character(gt::as_raw_html(tbl)))
  })

  output$models_comparison <- renderPlot({
    mods <- hierarchical_models()
    req(mods)

    coef_list <- lapply(seq_along(mods), function(i) {
      coefs <- coef(mods[[i]])
      coefs <- coefs[names(coefs) != "(Intercept)"]

      if (length(coefs) == 0) {
        return(NULL)
      }

      data.frame(
        Etape = i,
        Variable = names(coefs),
        Coefficient = as.numeric(coefs),
        stringsAsFactors = FALSE
      )
    })

    coef_df <- do.call(rbind, coef_list)

    req(!is.null(coef_df), nrow(coef_df) > 0)

    ggplot(
      coef_df,
      aes(
        x = Etape,
        y = Coefficient,
        group = Variable,
        color = Variable
      )
    ) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        linewidth = 0.8,
        color = "grey50"
      ) +
      geom_line(
        linewidth = 1.2
      ) +
      geom_point(
        size = 3.5
      ) +
      scale_x_continuous(
        breaks = seq_along(mods),
        labels = paste0("M", seq_along(mods))
      ) +
      labs(
        title = "Évolution des coefficients de régression",
        subtitle = "Les prédicteurs apparaissent à partir de leur étape d'entrée",
        x = "Modèle hiérarchique",
        y = "Coefficient estimé",
        color = "Prédicteur"
      ) +
      theme_minimal(base_size = 16) +
      theme(
        plot.title = element_text(
          size = 20,
          face = "bold"
        ),
        plot.subtitle = element_text(
          size = 15
        ),
        axis.title = element_text(
          size = 16
        ),
        axis.text = element_text(
          size = 14
        ),
        legend.title = element_text(
          size = 15
        ),
        legend.text = element_text(
          size = 14
        ),
        legend.position = "right"
      )
  })

  output$collinearity_decomposition <- renderUI({
    req(model())

    mod <- model()

    term_names <- attr(terms(mod), "term.labels")

    # La colinéarité n'a de sens qu'avec au moins deux prédicteurs
    if (length(term_names) < 2) {
      return(
        div(
          class = "alert alert-secondary",
          strong("Un seul prédicteur dans le modèle. "),
          "La colinéarité entre prédicteurs ne peut pas être évaluée."
        )
      )
    }

    # ------------------------------------------------------------
    # VIF et tolérance
    # ------------------------------------------------------------

    vif_values <- car::vif(mod)

    if (is.matrix(vif_values)) {
      # Cas où le modèle contient des termes à plusieurs degrés
      # de liberté, par exemple des facteurs.
      vif_df <- data.frame(
        Prédicteur = rownames(vif_values),
        GVIF = vif_values[, "GVIF"],
        ddl = vif_values[, "Df"],
        GVIF_ajusté = vif_values[, "GVIF^(1/(2*Df))"],
        row.names = NULL,
        check.names = FALSE
      )

      vif_table <- vif_df %>%
        gt() %>%
        cols_label(
          Prédicteur = "Prédicteur",
          GVIF = "GVIF",
          ddl = "ddl",
          GVIF_ajusté = "GVIF ajusté"
        ) %>%
        fmt_number(
          columns = c(GVIF, GVIF_ajusté),
          decimals = 3
        ) %>%
        tab_header(
          title = "VIF et tolérance",
          subtitle = "Mesure de la redondance entre les prédicteurs"
        ) %>%
        tab_source_note(
          source_note = md(
            "Pour les termes à plusieurs degrés de liberté, le GVIF ajusté est présenté plutôt qu'un VIF ordinaire."
          )
        ) %>%
        opt_row_striping() %>%
        tab_options(
          table.width = pct(100),
          heading.title.font.size = "large",
          heading.subtitle.font.size = "medium"
        )

      vif_for_interpretation <- vif_df$GVIF_ajusté^2
      names(vif_for_interpretation) <- vif_df$Prédicteur
    } else {
      vif_df <- data.frame(
        Prédicteur = names(vif_values),
        VIF = as.numeric(vif_values),
        Tolérance = 1 / as.numeric(vif_values),
        row.names = NULL,
        check.names = FALSE
      )

      vif_table <- vif_df %>%
        gt() %>%
        cols_label(
          Prédicteur = "Prédicteur",
          VIF = "VIF",
          Tolérance = "Tolérance"
        ) %>%
        fmt_number(
          columns = c(VIF, Tolérance),
          decimals = 3
        ) %>%
        tab_header(
          title = "VIF et tolérance",
          subtitle = "Mesure de la redondance entre les prédicteurs"
        ) %>%
        opt_row_striping() %>%
        tab_options(
          table.width = pct(100),
          heading.title.font.size = "large",
          heading.subtitle.font.size = "medium"
        )

      vif_for_interpretation <- vif_df$VIF
      names(vif_for_interpretation) <- vif_df$Prédicteur
    }

    # ------------------------------------------------------------
    # Indices de conditionnement
    # ------------------------------------------------------------

    coll_diag <- olsrr::ols_coll_diag(mod)
    cond_df <- as.data.frame(coll_diag$eig_cindex)

    condition_table <- cond_df %>%
      gt() %>%
      fmt_number(
        columns = where(is.numeric),
        decimals = 3
      ) %>%
      tab_header(
        title = "Structure de colinéarité",
        subtitle = "Valeurs propres, indices de conditionnement et proportions de variance"
      ) %>%
      opt_row_striping() %>%
      tab_options(
        table.width = pct(100),
        heading.title.font.size = "large",
        heading.subtitle.font.size = "medium"
      )

    # ------------------------------------------------------------
    # Interprétation
    # ------------------------------------------------------------

    max_vif <- max(vif_for_interpretation, na.rm = TRUE)

    problematic_vars <- names(
      vif_for_interpretation[vif_for_interpretation >= 5]
    )

    if (max_vif < 5) {
      interpretation <- tagList(
        strong("Lecture : "),
        "aucun indice important de colinéarité n'apparaît selon les VIF. ",
        "Les prédicteurs semblent fournir suffisamment d'information distincte."
      )
    } else if (max_vif < 10) {
      vars_txt <- paste(problematic_vars, collapse = ", ")

      interpretation <- tagList(
        strong("Lecture : "),
        "une colinéarité notable apparaît pour ",
        strong(vars_txt),
        ". Les coefficients associés peuvent être plus sensibles à l'ajout ou au retrait d'autres prédicteurs."
      )
    } else {
      vars_txt <- paste(problematic_vars, collapse = ", ")

      interpretation <- tagList(
        strong("Lecture : "),
        "la colinéarité est importante pour ",
        strong(vars_txt),
        ". L'estimation séparée de leurs coefficients peut devenir instable et doit être interprétée avec prudence."
      )
    }

    tagList(
      layout_columns(
        col_widths = c(8, 4),
        card(
          fill = FALSE,
          HTML(gt::as_raw_html(vif_table))
        ),
        card(
          fill = FALSE,
          card_header("Interprétation"),
          div(
            interpretation,
            br(),
            tags$small(
              "Les valeurs de 5 et 10 sont des repères usuels, ",
              "et non des seuils de décision absolus."
            )
          )
        )
      ),
      br(),
      card(
        fill = FALSE,
        HTML(gt::as_raw_html(condition_table)),
        div(
          style = "margin-top: 0.75rem;",
          tags$small(
            "Un indice de conditionnement élevé signale une dimension presque dépendante ",
            "entre les prédicteurs. Des proportions de variance élevées pour plusieurs ",
            "coefficients sur cette même dimension permettent d'identifier les variables concernées."
          )
        )
      )
    )
  })
  
    # Distances de Mahalanobis (calcul centralisé, réutilisé par le résumé et le graphique)
  mahalanobis_stats <- reactive({
    req(model())

    X <- model.matrix(model())[, -1, drop = FALSE]

    center <- colMeans(X)
    cov_mat <- cov(X)

    maha_dist <- mahalanobis(
      X,
      center = center,
      cov = cov_mat
    )

    df <- ncol(X)
    crit_val <- qchisq(0.975, df = df)

    list(
      maha_dist = maha_dist,
      df = df,
      crit_val = crit_val
    )
  })

  output$mahalanobis_results <- renderUI({
    stats <- mahalanobis_stats()

    maha_dist <- stats$maha_dist
    df <- stats$df
    crit_val <- stats$crit_val

    flagged <- which(maha_dist > crit_val)
    n_flagged <- length(flagged)

    if (n_flagged == 0) {
      interpretation <- tagList(
        strong("Lecture : "),
        "aucune observation ne dépasse le repère retenu pour la distance de Mahalanobis."
      )
    } else {
      interpretation <- tagList(
        strong("Lecture : "),
        n_flagged,
        if (n_flagged == 1) {
          " observation présente"
        } else {
          " observations présentent"
        },
        " une configuration inhabituelle des prédicteurs : ",
        strong(paste(flagged, collapse = ", ")),
        "."
      )
    }

    tagList(
      div(
        class = "alert alert-light",
        interpretation
      ),
      tags$p(
        strong("Repère utilisé : "),
        sprintf("%.2f", crit_val),
        " (χ², ",
        df,
        " ddl, percentile 97,5 %)."
      ),
      tags$small(
        "Une grande distance de Mahalanobis indique une combinaison inhabituelle ",
        "des valeurs des prédicteurs. Elle ne signifie pas automatiquement que ",
        "l'observation doit être supprimée."
      )
    )
  })
  
    # Graphique des distances de Mahalanobis
  output$mahalanobis_plot <- renderPlot({
    stats <- mahalanobis_stats()

    maha_dist <- stats$maha_dist
    crit_val <- stats$crit_val

    plot_data <- data.frame(


      Observation = seq_along(maha_dist),
      Distance = maha_dist
    )

    ggplot(
      plot_data,
      aes(x = Observation, y = Distance)
    ) +
      geom_point(
        size = 2.3,
        alpha = 0.70
      ) +
      geom_hline(
        yintercept = crit_val,
        linetype = "dashed",
        linewidth = 0.9
      ) +
      labs(
        x = "Observation",
        y = "Distance de Mahalanobis"
      ) +
      theme_minimal(base_size = 15) +
      theme(
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 13)
      )
  })

  # Pour l'affichage conditionnel du bouton
  output$download_button <- renderUI({
    req(data_rv())
    downloadButton("download_data", "Sauvegarder (CSV)", class = "btn-info")
  })

  # Pour la fonctionnalité de téléchargement
  output$download_data <- downloadHandler(
    filename = function() {
      paste("regression_data_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv", sep = "")
    },
    content = function(file) {
      write.csv(data_rv(), file, row.names = FALSE)
    }
  )
}

shinyApp(ui = ui, server = server)
