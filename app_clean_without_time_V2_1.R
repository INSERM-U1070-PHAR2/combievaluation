library("renv")
renv::restore()

library("shiny")
library("shinyFiles")
library("bslib")
library("tidyverse")
library("readxl")
library("ggpubr")
library("writexl")
library("waiter")
library("bslibdash")
#library("rsconnect")

# general function within main function ----------------------

filter_data = function(data,
                       strain_var = unique(data$strain),
                       compound_1_var = unique(data$compound_1),
                       compound_2_var = unique(data$compound_2),
                       treatment_type = "all"
){
  #data = dataframe with column strain, compound_1 et compound_2
  #strain = name of the strain(s) as a character input
  #output filtered dataframe with choosen parameters
  #default full dataframe
  prefiltered_data = dplyr::filter(data, 
                                   strain %in% strain_var,
                                   compound_1 %in% c(compound_1_var,compound_2_var),
                                   compound_1 %in% c(compound_1_var,compound_2_var)
  )
  if (treatment_type == "all")
    return(prefiltered_data)
  if (treatment_type == "monotherapy_compound_1"){
    mono_atf1 <- dplyr::filter(data, compound_1 == compound_1_var & compound_2_conc == 0 & strain == strain_var)
    
    mono_atf2 <- dplyr::filter(data, compound_2 == compound_1_var & compound_1_conc == 0 & strain == strain_var) |> 
      dplyr::rename(compound_1 = compound_2,
                    compound_1_conc = compound_2_conc,
                    compound_2 = compound_1,
                    compound_2_conc = compound_1_conc)
    
    mono_df <- bind_rows(mono_atf1,mono_atf2)
    return(mono_df)
  }
  if (treatment_type == "monotherapy_compound_2"){
    mono_atf1 <- dplyr::filter(data, compound_1 == compound_2_var & compound_2_conc == 0 & strain == strain_var) |> 
      dplyr::rename(compound_1 = compound_2,
                    compound_1_conc = compound_2_conc,
                    compound_2 = compound_1,
                    compound_2_conc = compound_1_conc)
    
    mono_atf2 <- dplyr::filter(data, compound_2 == compound_2_var & compound_1_conc == 0 & strain == strain_var) 
    
    mono_df <- bind_rows(mono_atf1,mono_atf2)
    return(mono_df)
    
  }
  if (treatment_type == "bitherapy")
    dplyr::filter(prefiltered_data, compound_1 == compound_1_var & compound_2 == compound_2_var & compound_1_conc != 0 & compound_2_conc != 0) %>% 
    return()
}

reg_monotherapy_est_Emax = function(data,
                                    treatment_conc) {
  modified_data = rename(data, C_A = all_of(treatment_conc))
  
  init_logEC50A = modified_data %>%
    pull(C_A) %>%
    unique() %>%
    median()
  
  init_parameters_lower = c(H_A = 0.5, logEC50_A = log(init_logEC50A/1000000), Emax_A = 0)
  init_parameters_upper = c(H_A = 2, logEC50_A = log(init_logEC50A*1000000), Emax_A = 1)
  nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B=0,
      Emax_A,
      exp(logEC50_A),
      H_A,
      Emax_B=1,
      EC50_B=1,
      H_B=1,
      Int_AB = 0,
      EC50_Int_AB = 1,
      H_Int_AB = 1,
      Int_BA = 0,
      EC50_Int_BA = 1,
      H_Int_BA = 1
    ), 
    data = modified_data,
    start_lower = init_parameters_lower,
    start_upper = init_parameters_upper,
    iter = 20000,
    supp_errors = 'Y'
  )
}

reg_monotherapy_no_est_Emax = function(data,
                                       treatment_conc) {
  modified_data = rename(data, C_A = all_of(treatment_conc))
  
  init_logEC50A = modified_data %>%
    pull(C_A) %>%
    unique() %>%
    median()
  
  init_parameters_lower = c(H_A = 0.5, logEC50_A = log(init_logEC50A/1000000))
  init_parameters_upper = c(H_A = 2, logEC50_A = log(init_logEC50A*1000000))
  nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B=0,
      Emax_A=1,
      exp(logEC50_A),
      H_A,
      Emax_B=1,
      EC50_B=1,
      H_B=1,
      Int_AB = 0,
      EC50_Int_AB = 1,
      H_Int_AB = 1,
      Int_BA = 0,
      EC50_Int_BA = 1,
      H_Int_BA = 1
    ), 
    data = modified_data,
    start_lower = init_parameters_lower,
    start_upper = init_parameters_upper,
    iter = 20000,
    supp_errors = 'Y'
  )
}

GPDI_EC50_function = function(C_A,
                              C_B,
                              Emax_A,
                              EC50_A,
                              H_A,
                              Emax_B,
                              EC50_B,
                              H_B,
                              Int_AB,
                              EC50_Int_AB,
                              H_Int_AB,
                              Int_BA,
                              EC50_Int_BA,
                              H_Int_BA) {
  E_A = (Emax_A * C_A ^ H_A) / ((EC50_A * (
    1 + C_B ^ H_Int_AB / (EC50_Int_AB ^ H_Int_AB + C_B ^ H_Int_AB) * Int_AB
  )) ^ H_A + C_A ^ H_A)
  
  E_B = (Emax_B * C_B ^ H_B) / ((EC50_B * (
    1 + C_A ^ H_Int_BA / (EC50_Int_BA ^ H_Int_BA + C_A ^ H_Int_BA) * Int_BA
  )) ^ H_B + C_B ^ H_B)
  
  E_comb = E_A + E_B - E_A * E_B
  
  return(E_comb)
}

GPDI_EC50_conc_indep_function = function(C_A,
                                         C_B,
                                         Emax_A,
                                         EC50_A,
                                         H_A,
                                         Emax_B,
                                         EC50_B,
                                         H_B,
                                         Int_AB,
                                         EC50_Int_AB,
                                         H_Int_AB,
                                         Int_BA,
                                         EC50_Int_BA,
                                         H_Int_BA) {
  E_A = (Emax_A * C_A ^ H_A) / ((EC50_A * (
    1 + Int_AB
  )) ^ H_A + C_A ^ H_A)
  
  E_B = (Emax_B * C_B ^ H_B) / ((EC50_B * (
    1 + Int_BA
  )) ^ H_B + C_B ^ H_B)
  
  E_comb = E_A + E_B - E_A * E_B
  
  return(E_comb)
}



sim_monotherapy = function(data,
                           treatment_conc,
                           nls_model
                           
){
  modified_data = rename(data, C_A = all_of(treatment_conc))
  unique_c_A_values_without_0 = unique(modified_data$C_A)[unique(modified_data$C_A)>0]
  conc_to_simulate = expand.grid(C_A = c(2^(seq(log2(min(unique_c_A_values_without_0)), log2(max(unique_c_A_values_without_0)), length.out = 100)),unique(modified_data$C_A)))
  sim_data = mutate(conc_to_simulate, sim_monoth = predict(nls_model,
                                                           newdata = conc_to_simulate)) %>% 
    rename(!!treatment_conc := C_A)
  return(sim_data)
}

function_graph_sim_monot = function(data1,
                                    data2,
                                    treatment_conc,
                                    xaxis,
                                    name,
                                    filepath
){
  #data1 = dataframe with one compound and real data
  #data2 = dataframe with one compound and simulated data
  #name = name of the plot
  #filepath = file to save the plot
  ggplot(data = data1,
         mapping = aes(x=.data[[treatment_conc]],y=percent_inhibition,
                       color=as.factor(replicate)))+
    geom_point()+
    geom_line(data = data2, mapping = aes(x=.data[[treatment_conc]],y=sim_monoth,shape = NULL, color = NULL),color="red",linewidth = 1)+
    scale_x_continuous(name = paste0(xaxis, " (mg/L)"), labels = scales::comma,trans="log2")+
    scale_y_continuous(name = "Inhibition percentage (%)", breaks = c(0,0.2,0.4,0.6,0.8,1))+
    facet_wrap(as.formula("~strain"),labeller = "label_both")+
    labs(color = "Replicate:")+
    theme_bw()
  
  ggsave(filename = paste0(name, ".png"),
         path = filepath,
         width = 16,
         height = 10,
         units = "cm",
         scale=2,
         create.dir = TRUE)
}

reg_bitherapy_no_est = function(data_compound1and2,
                                treatmentA_conc,
                                treatmentB_conc,
                                nls_mono_A,
                                nls_mono_B
                                
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc)) %>% mutate(
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]), 
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  reg_A_on_B_no_est = nls(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A_fix,
      H_A_fix,
      Emax_B_fix,
      EC50_B_fix,
      H_B_fix,
      INT,
      EC50_Int_AB_fix,
      H_Int_AB = 1,
      INT,
      EC50_Int_BA_fix,
      H_Int_BA = 1
    ),
    data = modified_data,
    start = c(INT = 0),
    lower = c(INT = -0.999),
    algorithm = "port",
    control = list(maxiter=0,warnOnly=T))
  return(reg_A_on_B_no_est)
}

reg_bitherapy_common_INT = function(data_compound1and2,
                                    treatmentA_conc,
                                    treatmentB_conc,
                                    nls_mono_A,
                                    nls_mono_B
                                    
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc)) %>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]), 
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  reg_A_on_B_common_INT = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = INT,
      EC50_Int_AB =  EC50_Int_AB_fix,
      H_Int_AB = 1,
      Int_BA = INT,
      EC50_Int_BA = EC50_Int_BA_fix,
      H_Int_BA = 1
    ),
    data = modified_data,
    start_lower = c(INT = -0.1),
    start_upper = c(INT = 0.1),
    iter = 20,
    supp_errors = 'Y',
    lower = c(INT = -0.999))
  return(reg_A_on_B_common_INT)
}

reg_bitherapy_INT_A_on_B = function(data_compound1and2,
                                    treatmentA_conc,
                                    treatmentB_conc,
                                    nls_mono_A,
                                    nls_mono_B
                                    
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]), 
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  reg_INT_A_on_B = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = 0,
      EC50_Int_AB = EC50_Int_AB_fix,
      H_Int_AB = 1,
      Int_BA = INT,
      EC50_Int_BA = EC50_Int_BA_fix,
      H_Int_BA = 1
    ),
    data = modified_data,
    lower = c(INT = -0.999),
    start_lower = c(INT = -0.1),
    start_upper = c(INT = 0.1),
    iter = 20,
    supp_errors = 'Y')
  return(reg_INT_A_on_B)
}

reg_bitherapy_INT_A_on_B_conc_indep = function(data_compound1and2,
                                               treatmentA_conc,
                                               treatmentB_conc,
                                               nls_mono_A,
                                               nls_mono_B
                                               
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]) ,
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]))
  
  reg_INT_A_on_B_conc_indep = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_conc_indep_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = 0,
      EC50_Int_AB = EC50_Int_AB_fix,
      H_Int_AB = 1,
      Int_BA = INT,
      EC50_Int_BA = 0,
      H_Int_BA = 1
    ),
    data = modified_data,
    lower = c(INT = -0.999),
    start_lower = c(INT = -0.1),
    start_upper = c(INT = 0.1),
    iter = 20,
    supp_errors = 'Y')
  return(reg_INT_A_on_B_conc_indep)
}

reg_bitherapy_INT_A_on_B_EC50_INT = function(data_compound1and2,
                                             treatmentA_conc,
                                             treatmentB_conc,
                                             nls_mono_A,
                                             nls_mono_B
                                             
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]),
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]))
  
  reg_INT_A_on_B_EC50_INT = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = 0,
      EC50_Int_AB = EC50_Int_AB_fix,
      H_Int_AB = 1,
      Int_BA = INT,
      EC50_Int_BA = exp(EC50_Int_BA),
      H_Int_BA = 1
    ),
    data = modified_data,
    start_lower = c(INT = -0.1, EC50_Int_BA=log(0.01)),
    start_upper = c(INT = 0.1, EC50_Int_BA=log(100)),
    iter = 20,
    supp_errors = 'Y',
    lower = c(INT = -0.999,EC50_Int_BA=-10))
  return(reg_INT_A_on_B_EC50_INT)
}

reg_bitherapy_INT_A_on_B_H_INT = function(data_compound1and2,
                                          treatmentA_conc,
                                          treatmentB_conc,
                                          nls_mono_A,
                                          nls_mono_B
                                          
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]), 
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  reg_INT_A_on_B_H_INT = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = 0,
      EC50_Int_AB = EC50_Int_AB_fix,
      H_Int_AB = 1,
      Int_BA = INT,
      EC50_Int_BA = EC50_Int_BA_fix,
      H_Int_BA
    ),
    data = modified_data,
    start_lower = c(INT = -0.1, H_Int_BA = 0.1),
    start_upper = c(INT = 0.1, H_Int_BA = 2),
    iter = 20,
    supp_errors = 'Y',
    lower = c(INT = -0.999,H_Int_BA=0))
  return(reg_INT_A_on_B_H_INT)
}

reg_bitherapy_INT_B_on_A = function(data_compound1and2,
                                    treatmentA_conc,
                                    treatmentB_conc,
                                    nls_mono_A,
                                    nls_mono_B
                                    
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]), 
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  
  reg_INT_B_on_A = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = INT,
      EC50_Int_AB = EC50_Int_AB_fix,
      H_Int_AB = 1,
      Int_BA = 0,
      EC50_Int_BA = EC50_Int_BA_fix,
      H_Int_BA = 1
    ),
    data = modified_data,
    start_lower = c(INT = -0.1),
    start_upper = c(INT = 0.1),
    iter = 20,
    supp_errors = 'Y')
  return(reg_INT_B_on_A)
}

reg_bitherapy_INT_B_on_A_conc_indep = function(data_compound1and2,
                                               treatmentA_conc,
                                               treatmentB_conc,
                                               nls_mono_A,
                                               nls_mono_B
                                               
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]) ,
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  reg_INT_B_on_A_conc_indep = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_conc_indep_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = INT,
      EC50_Int_AB = 0,
      H_Int_AB = 1,
      Int_BA = 0,
      EC50_Int_BA = EC50_Int_BA_fix,
      H_Int_BA = 1
    ),
    data = modified_data,
    start_lower = c(INT = -0.1),
    start_upper = c(INT = 0.1),
    iter = 20,
    supp_errors = 'Y')
  return(reg_INT_B_on_A_conc_indep)
}

reg_bitherapy_INT_B_on_A_EC50_INT = function(data_compound1and2,
                                             treatmentA_conc,
                                             treatmentB_conc,
                                             nls_mono_A,
                                             nls_mono_B
                                             
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]), 
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  reg_INT_B_on_A_EC50_INT = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = INT,
      exp(EC50_Int_AB),
      H_Int_AB = 1,
      Int_BA = 0,
      EC50_Int_BA = EC50_Int_BA_fix,
      H_Int_BA = 1
    ),
    data = modified_data,
    start_lower = c(INT = -0.1, EC50_Int_AB=log(0.01)),
    start_upper = c(INT = 0.1,EC50_Int_AB=log(100)),
    iter = 20,
    supp_errors = 'Y',
    lower = c(INT = -0.999,EC50_Int_AB=-10))
  return(reg_INT_B_on_A_EC50_INT)
}

reg_bitherapy_INT_B_on_A_H_INT = function(data_compound1and2,
                                          treatmentA_conc,
                                          treatmentB_conc,
                                          nls_mono_A,
                                          nls_mono_B
                                          
) {
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))%>% mutate(
    
    Emax_A_fix = tryCatch(coef(nls_mono_A)[["Emax_A"]],error = function(e) 1),
    Emax_B_fix = tryCatch(coef(nls_mono_B)[["Emax_A"]],error = function(e) 1),
    EC50_A_fix = exp(coef(nls_mono_A)[["logEC50_A"]]), 
    H_A_fix = coef(nls_mono_A)[["H_A"]],
    EC50_B_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    H_B_fix = coef(nls_mono_B)[["H_A"]],
    EC50_Int_AB_fix = exp(coef(nls_mono_B)[["logEC50_A"]]),
    EC50_Int_BA_fix = exp(coef(nls_mono_A)[["logEC50_A"]]))
  
  reg_INT_B_on_A_H_INT = nls.multstart::nls_multstart(
    percent_inhibition ~ GPDI_EC50_function(
      C_A,
      C_B,
      Emax_A_fix,
      EC50_A = EC50_A_fix,
      H_A = H_A_fix,
      Emax_B_fix,
      EC50_B = EC50_B_fix,
      H_B = H_B_fix,
      Int_AB = INT,
      EC50_Int_AB = EC50_Int_AB_fix,
      H_Int_AB,
      Int_BA = 0,
      EC50_Int_BA = EC50_Int_BA_fix,
      H_Int_BA = 1
    ),
    data = modified_data,
    start_lower = c(INT = -0.1, H_Int_AB=0.1),
    start_upper = c(INT = 0.1, H_Int_AB=2),
    iter = 20,
    supp_errors = 'Y',
    lower = c(INT = -0.999,H_Int_AB=0))
  return(reg_INT_B_on_A_H_INT)
}

OFV_and_AIC_calculation = function(no_est,
                                   common_INT,
                                   INT_A_on_B,
                                   INT_A_on_B_conc_indep,
                                   INT_A_on_B_EC50_INT,
                                   INT_A_on_B_H_INT,
                                   INT_B_on_A,
                                   INT_B_on_A_conc_indep,
                                   INT_B_on_A_EC50_INT,
                                   INT_B_on_A_H_INT
){
  OFV_and_AIC = tribble(
    ~ model,
    ~ OFV,
    ~ AIC,
    ~ nls_object,
    "Bliss only",as.numeric(-2 *logLik(no_est)),AIC(no_est),get("no_est"),
    "INT common",as.numeric(-2 *logLik(common_INT)),AIC(common_INT),get("common_INT"),
    "INT_A_on_B",as.numeric(-2 *logLik(INT_A_on_B)),AIC(INT_A_on_B),get("INT_A_on_B"),
    "INT_A_on_B_conc_indep",as.numeric(-2 *logLik(INT_A_on_B_conc_indep)),AIC(INT_A_on_B_conc_indep),get("INT_A_on_B_conc_indep"),
    "INT_A_on_B_EC50_INT",as.numeric(-2 *logLik(INT_A_on_B_EC50_INT)),AIC(INT_A_on_B_EC50_INT),get("INT_A_on_B_EC50_INT"),
    "INT_A_on_B_H_INT",as.numeric(-2 *logLik(INT_A_on_B_H_INT)),AIC(INT_A_on_B_H_INT),get("INT_A_on_B_H_INT"),
    "INT_B_on_A",as.numeric(-2 *logLik(INT_B_on_A)),AIC(INT_B_on_A),get("INT_B_on_A"),
    "INT_B_on_A_conc_indep",as.numeric(-2 *logLik(INT_B_on_A_conc_indep)),AIC(INT_B_on_A_conc_indep),get("INT_B_on_A_conc_indep"),
    "INT_B_on_A_EC50_INT",as.numeric(-2 *logLik(INT_B_on_A_EC50_INT)),AIC(INT_B_on_A_EC50_INT),get("INT_B_on_A_EC50_INT"),
    "INT_B_on_A_H_INT",as.numeric(-2 *logLik(INT_B_on_A_H_INT)),AIC(INT_B_on_A_H_INT),get("INT_B_on_A_H_INT")
  )
  return(OFV_and_AIC)
  
}

sim_bitherapy = function(data_compound1and2,
                         treatmentA_conc,
                         treatmentB_conc,
                         nls_model
                         
){
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))
  conc_to_simulate = expand.grid(C_A = c(2^(seq(log2(min(modified_data$C_A)), log2(max(modified_data$C_A)), length.out = 100)),unique(modified_data$C_A)),
                                 C_B = c(2^(seq(log2(min(modified_data$C_B)), log2(max(modified_data$C_B)), length.out = 100)),unique(modified_data$C_B)))
  sim_data = mutate(conc_to_simulate, sim_monoth = predict(nls_model,
                                                           newdata = conc_to_simulate)) %>% 
    rename(!!treatmentA_conc := C_A, !!treatmentB_conc := C_B)
  return(sim_data)
}

function_graph_sim_bithera = function(data_compound1and2,
                                      treatmentA_conc,
                                      treatmentB_conc,
                                      nls_model,
                                      sim_data,
                                      name,
                                      filepath
){
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))
  modified_data$C_A = round(modified_data$C_A, digits = 5) 
  modified_data$C_B = round(modified_data$C_B, digits = 5)
  modified_sim_data = rename(sim_data, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))
  modified_sim_data$C_A = round(modified_sim_data$C_A, digits = 5) 
  modified_sim_data$C_B = round(modified_sim_data$C_B, digits = 5)
  conc_to_simulate = expand.grid(C_A = seq(0, max(modified_data$C_A), length.out = 100),
                                 C_B = seq(0, max(modified_data$C_B), length.out = 100))
  sim_monoth = predict(nls_model,
                       newdata = conc_to_simulate)
  
  compoundA = modified_data$compound_1 %>% unique()
  
  values_CA = modified_data$C_A %>% unique()
  labels_CA = paste0(compoundA," (mg/L): ", values_CA)
  
  named_vector_labels_CA = setNames(labels_CA, values_CA)
  
  compoundB = modified_data$compound_2 %>% unique()
  
  values_CB = modified_data$C_B %>% unique()
  labels_CB = paste0(compoundB," (mg/L): ", values_CB)
  
  named_vector_labels_CB = setNames(labels_CB, values_CB)
  
  
  sim_data_plot_A = modified_sim_data %>% 
    filter(C_B %in% modified_data$C_B)
  
  plot_A = ggplot(modified_data,aes(x=C_A,y=percent_inhibition))+
    geom_point()+
    geom_line(data=sim_data_plot_A,mapping=aes(x=C_A,y=sim_monoth),color="red")+
    scale_x_continuous(name = paste0(compoundA, " (mg/L)"),labels = scales::comma,trans="log2")+
    scale_y_continuous(name = "Inhibition percentage (%)", breaks = c(0,0.2,0.4,0.6,0.8,1))+
    facet_wrap(~C_B,
               labeller = labeller(C_B = named_vector_labels_CB))+
    theme_bw()
  
  sim_data_plot_B = modified_sim_data %>% 
    filter(C_A %in% modified_data$C_A)
  
  plot_B = ggplot(modified_data,aes(x=C_B,y=percent_inhibition))+
    geom_point()+
    geom_line(data=sim_data_plot_B,mapping=aes(x=C_B,y=sim_monoth),color="red")+
    scale_x_continuous(name = paste0(compoundB, " (mg/L)"),labels = scales::comma,trans="log2")+
    scale_y_continuous(name = "Inhibition percentage (%)", breaks = c(0,0.2,0.4,0.6,0.8,1))+
    facet_wrap(~C_A,
               labeller = labeller(C_A = named_vector_labels_CA))+
    theme_bw()
  
  final_plot = ggarrange(plotlist = list(plot_A,plot_B) ,
                         ncol = 2)
  ggsave(filename = str_c(name, ".png"),
         plot = final_plot,
         path = filepath,
         width = 16,
         height = 10,
         units = "cm",
         scale=2,
         create.dir = TRUE)
}

E_mono_A = function(Emax_A,
                    C_A,
                    H_A,
                    EC50_A,
                    C_B = 0,
                    H_Int_AB = 1,
                    EC50_Int_AB = 1,
                    Int_AB = 0
){
  effect = (Emax_A * C_A ^ H_A) / ((EC50_A * (
    1 + C_B ^ H_Int_AB / (EC50_Int_AB ^ H_Int_AB + C_B ^ H_Int_AB) * Int_AB
  )) ^ H_A + C_A ^ H_A)
  
  return(effect)
}

E_mono_B = function(Emax_B,
                    C_B,
                    H_B,
                    EC50_B,
                    C_A = 0,
                    H_Int_AB = 1,
                    EC50_Int_AB = 1,
                    Int_AB = 0
){
  effect = (Emax_B * C_B ^ H_B) / ((EC50_B * (
    1 + C_A ^ H_Int_AB / (EC50_Int_AB ^ H_Int_AB + C_A ^ H_Int_AB) * Int_AB
  )) ^ H_B + C_B ^ H_B)
  
  return(effect)
}

sim_effect = function(data_compound1and2,
                      treatmentA_conc,
                      treatmentB_conc,
                      nls_model
                      
){
  modified_data = rename(data_compound1and2, C_A = all_of(treatmentA_conc), C_B = all_of(treatmentB_conc))
  final_data = mutate(modified_data, sim_effect = predict(nls_model))  |>  
    rename(!!treatmentA_conc := C_A, !!treatmentB_conc := C_B)
  
  data_residuel = final_data |> 
    mutate(residuel = percent_inhibition - sim_effect)
  
  return(data_residuel)
}


function_graph_residuel_pred_obsv = function(data_compound1and2,
                                             compound_1_select,
                                             compound_2_select,
                                             name_obs_pred,
                                             name_resid,
                                             filepath
){
  
  
  obs_vs_pred = ggplot(data = data_compound1and2,
                       mapping = aes(x=sim_effect,y=percent_inhibition))+
    geom_point(color = "black", size = 2, pch = 21, fill = "grey70")+
    geom_abline(aes(slope = 1, intercept = 0:0), linewidth = 1, linetype = "dashed", color = "black")+
    scale_x_continuous(name = "Predicted values")+
    scale_y_continuous(name = "Observed values")+
    theme_bw()
  
  
  ggsave(filename = str_c(name_obs_pred, ".png"),
         plot = obs_vs_pred,
         path = paste0(filepath,"/observation_vs_prediction/",compound_1_select,"_",compound_2_select),
         width = 16,
         height = 10,
         units = "cm",
         scale=2,
         create.dir = TRUE)
  
  resid = ggplot(data = data_compound1and2,
                 mapping = aes(y=residuel,x=percent_inhibition))+
    geom_point(color = "black", size = 2, pch = 21, fill = "grey70")+
    geom_hline(yintercept = 0, linewidth = 1, linetype = "solid", color = "black")+
    geom_hline(yintercept = c(-0.2,0.2), linewidth = 1, linetype = "dashed", color = "red")+
    scale_x_continuous(name = "Observed values")+
    scale_y_continuous(name = "Residual values")+
    theme_bw()
  
  
  ggsave(filename = str_c(name_resid, ".png"),
         plot = resid,
         path = paste0(filepath,"/residual/",compound_1_select,"_",compound_2_select),
         width = 16,
         height = 10,
         units = "cm",
         scale=2,
         create.dir = TRUE)
}


# main function ----------------------

full_analysis = function(dataset,
                         strain,
                         compound_1,
                         compound_2,
                         file_path_monoth,
                         file_path_bith,
                         file_path_verif)
{ 
  
  main_dataset = dataset
  
  filter_dataset_compound1 = filter_data(data = main_dataset,
                                         strain_var = strain,
                                         compound_1_var = compound_1,
                                         treatment_type = "monotherapy_compound_1")
  
  filter_dataset_compound2 = filter_data(data = main_dataset,
                                         strain_var = strain,
                                         compound_2_var = compound_2,
                                         treatment_type = "monotherapy_compound_2")
  
  filter_dataset_compound1and2 = filter_data(data = main_dataset,
                                             strain_var = strain,
                                             compound_1_var = compound_1,
                                             compound_2_var = compound_2,
                                             treatment_type = "bitherapy")
  
  reg_mono_compound1_est_Emax = reg_monotherapy_est_Emax(data = filter_dataset_compound1, 
                                                         treatment_conc = "compound_1_conc")
  
  reg_mono_compound1_no_est_Emax = reg_monotherapy_no_est_Emax(data = filter_dataset_compound1, 
                                                               treatment_conc = "compound_1_conc")
  
  final_param_compound1_est_Emax = reg_mono_compound1_est_Emax$m$getAllPars()
  
  final_param_compound1_no_est_Emax = reg_mono_compound1_no_est_Emax$m$getAllPars()
  
  sim_data_compound1_est_Emax = sim_monotherapy(data = filter_dataset_compound1,
                                                treatment_conc = "compound_1_conc",
                                                nls_model = reg_mono_compound1_est_Emax)
  
  sim_data_compound1_no_est_Emax = sim_monotherapy(data = filter_dataset_compound1,
                                                   treatment_conc = "compound_1_conc",
                                                   nls_model = reg_mono_compound1_no_est_Emax)
  
  plot_compound1_est_Emax = function_graph_sim_monot(data1 = filter_dataset_compound1,
                                                     data2 = sim_data_compound1_est_Emax,
                                                     treatment_conc = "compound_1_conc",
                                                     xaxis = compound_1,
                                                     name = paste0("monoth_",compound_1,"_",strain),
                                                     filepath = paste0(file_path_monoth,"_est_Emax/",compound_1))
  
  message(paste0("Monotherapy figure created at: ",file_path_monoth,"_est_Emax/","monoth_",compound_1,"_",strain))
  
  plot_compound1_no_est_Emax = function_graph_sim_monot(data1 = filter_dataset_compound1,
                                                        data2 = sim_data_compound1_no_est_Emax,
                                                        treatment_conc = "compound_1_conc",
                                                        xaxis = compound_1,
                                                        name = paste0("monoth_",compound_1,"_",strain),
                                                        filepath = paste0(file_path_monoth,"_no_est_Emax/",compound_1))
  
  message(paste0("Monotherapy figure created at: ",file_path_monoth,"_no_est_Emax/","monoth_",compound_1,"_",strain))
  
  reg_mono_compound2_est_Emax = reg_monotherapy_est_Emax(data = filter_dataset_compound2, 
                                                         treatment_conc = "compound_2_conc")
  
  reg_mono_compound2_no_est_Emax = reg_monotherapy_no_est_Emax(data = filter_dataset_compound2, 
                                                               treatment_conc = "compound_2_conc")
  
  final_param_compound2_est_Emax = reg_mono_compound2_est_Emax$m$getAllPars()
  names(final_param_compound2_est_Emax) = gsub("_A","_B",names(final_param_compound2_est_Emax))
  
  final_param_compound2_no_est_Emax = reg_mono_compound2_no_est_Emax$m$getAllPars()
  names(final_param_compound2_no_est_Emax) = gsub("_A","_B",names(final_param_compound2_no_est_Emax))
  
  sim_data_compound2_est_Emax = sim_monotherapy(data = filter_dataset_compound2,
                                                treatment_conc = "compound_2_conc",
                                                nls_model = reg_mono_compound2_est_Emax)
  
  sim_data_compound2_no_est_Emax = sim_monotherapy(data = filter_dataset_compound2,
                                                   treatment_conc = "compound_2_conc",
                                                   nls_model = reg_mono_compound2_no_est_Emax)
  
  plot_compound2_est_Emax = function_graph_sim_monot(data1 = filter_dataset_compound2,
                                                     data2 = sim_data_compound2_est_Emax,
                                                     treatment_conc = "compound_2_conc",
                                                     xaxis = compound_2,
                                                     name = paste0("monoth_",compound_2,"_",strain),
                                                     filepath = paste0(file_path_monoth,"_est_Emax/",compound_2))
  
  message(paste0("Monotherapy figure created at: ",file_path_monoth,"_est_Emax/","monoth_",compound_2,"_",strain))
  
  plot_compound2_no_est_Emax = function_graph_sim_monot(data1 = filter_dataset_compound2,
                                                        data2 = sim_data_compound2_no_est_Emax,
                                                        treatment_conc = "compound_2_conc",
                                                        xaxis = compound_2,
                                                        name = paste0("monoth_",compound_2,"_",strain),
                                                        filepath = paste0(file_path_monoth,"_no_est_Emax/",compound_2))
  
  message(paste0("Monotherapy figure created at: ",file_path_monoth,"_no_est_Emax/","monoth_",compound_2,"_",strain))
  
  message(paste0("Starting fitting bitherapy data"))
  
  r_bi_1 = reg_bitherapy_no_est(data_compound1and2 = filter_dataset_compound1and2,
                                treatmentA_conc = "compound_1_conc",
                                treatmentB_conc = "compound_2_conc",
                                nls_mono_A = reg_mono_compound1_no_est_Emax,
                                nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_2 = reg_bitherapy_common_INT(data_compound1and2 = filter_dataset_compound1and2,
                                    treatmentA_conc = "compound_1_conc",
                                    treatmentB_conc = "compound_2_conc",
                                    nls_mono_A = reg_mono_compound1_no_est_Emax,
                                    nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_3 = reg_bitherapy_INT_A_on_B(data_compound1and2 = filter_dataset_compound1and2,
                                    treatmentA_conc = "compound_1_conc",
                                    treatmentB_conc = "compound_2_conc",
                                    nls_mono_A = reg_mono_compound1_no_est_Emax,
                                    nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_4 = reg_bitherapy_INT_A_on_B_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                               treatmentA_conc = "compound_1_conc",
                                               treatmentB_conc = "compound_2_conc",
                                               nls_mono_A = reg_mono_compound1_no_est_Emax,
                                               nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_5 = reg_bitherapy_INT_A_on_B_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                             treatmentA_conc = "compound_1_conc",
                                             treatmentB_conc = "compound_2_conc",
                                             nls_mono_A = reg_mono_compound1_no_est_Emax,
                                             nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_6 = reg_bitherapy_INT_A_on_B_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                          treatmentA_conc = "compound_1_conc",
                                          treatmentB_conc = "compound_2_conc",
                                          nls_mono_A = reg_mono_compound1_no_est_Emax,
                                          nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_7 = reg_bitherapy_INT_B_on_A(data_compound1and2 = filter_dataset_compound1and2,
                                    treatmentA_conc = "compound_1_conc",
                                    treatmentB_conc = "compound_2_conc",
                                    nls_mono_A = reg_mono_compound1_no_est_Emax,
                                    nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_8 = reg_bitherapy_INT_B_on_A_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                               treatmentA_conc = "compound_1_conc",
                                               treatmentB_conc = "compound_2_conc",
                                               nls_mono_A = reg_mono_compound1_no_est_Emax,
                                               nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_9 = reg_bitherapy_INT_B_on_A_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                             treatmentA_conc = "compound_1_conc",
                                             treatmentB_conc = "compound_2_conc",
                                             nls_mono_A = reg_mono_compound1_no_est_Emax,
                                             nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_10 = reg_bitherapy_INT_B_on_A_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                           treatmentA_conc = "compound_1_conc",
                                           treatmentB_conc = "compound_2_conc",
                                           nls_mono_A = reg_mono_compound1_no_est_Emax,
                                           nls_mono_B = reg_mono_compound2_no_est_Emax)
  
  OFV_AIC_no_est_Emax = OFV_and_AIC_calculation(no_est = r_bi_1,
                                                common_INT = r_bi_2,
                                                INT_A_on_B = r_bi_3,
                                                INT_A_on_B_conc_indep = r_bi_4,
                                                INT_A_on_B_EC50_INT = r_bi_5,
                                                INT_A_on_B_H_INT = r_bi_6,
                                                INT_B_on_A = r_bi_7,
                                                INT_B_on_A_conc_indep = r_bi_8,
                                                INT_B_on_A_EC50_INT = r_bi_9,
                                                INT_B_on_A_H_INT= r_bi_10) |> 
    mutate(est_Emax = "no")
  
  r_bi_11 = reg_bitherapy_no_est(data_compound1and2 = filter_dataset_compound1and2,
                                 treatmentA_conc = "compound_1_conc",
                                 treatmentB_conc = "compound_2_conc",
                                 nls_mono_A = reg_mono_compound1_est_Emax,
                                 nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_21 = reg_bitherapy_common_INT(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_est_Emax,
                                     nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_31 = reg_bitherapy_INT_A_on_B(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_est_Emax,
                                     nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_41 = reg_bitherapy_INT_A_on_B_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                                treatmentA_conc = "compound_1_conc",
                                                treatmentB_conc = "compound_2_conc",
                                                nls_mono_A = reg_mono_compound1_est_Emax,
                                                nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_51 = reg_bitherapy_INT_A_on_B_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                              treatmentA_conc = "compound_1_conc",
                                              treatmentB_conc = "compound_2_conc",
                                              nls_mono_A = reg_mono_compound1_est_Emax,
                                              nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_61 = reg_bitherapy_INT_A_on_B_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                           treatmentA_conc = "compound_1_conc",
                                           treatmentB_conc = "compound_2_conc",
                                           nls_mono_A = reg_mono_compound1_est_Emax,
                                           nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_71 = reg_bitherapy_INT_B_on_A(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_est_Emax,
                                     nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_81 = reg_bitherapy_INT_B_on_A_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                                treatmentA_conc = "compound_1_conc",
                                                treatmentB_conc = "compound_2_conc",
                                                nls_mono_A = reg_mono_compound1_est_Emax,
                                                nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_91 = reg_bitherapy_INT_B_on_A_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                              treatmentA_conc = "compound_1_conc",
                                              treatmentB_conc = "compound_2_conc",
                                              nls_mono_A = reg_mono_compound1_est_Emax,
                                              nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_101 = reg_bitherapy_INT_B_on_A_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                            treatmentA_conc = "compound_1_conc",
                                            treatmentB_conc = "compound_2_conc",
                                            nls_mono_A = reg_mono_compound1_est_Emax,
                                            nls_mono_B = reg_mono_compound2_est_Emax)
  
  OFV_AIC_est_Emax = OFV_and_AIC_calculation(no_est = r_bi_11,
                                             common_INT = r_bi_21,
                                             INT_A_on_B = r_bi_31,
                                             INT_A_on_B_conc_indep = r_bi_41,
                                             INT_A_on_B_EC50_INT = r_bi_51,
                                             INT_A_on_B_H_INT = r_bi_61,
                                             INT_B_on_A = r_bi_71,
                                             INT_B_on_A_conc_indep = r_bi_81,
                                             INT_B_on_A_EC50_INT = r_bi_91,
                                             INT_B_on_A_H_INT= r_bi_101) |> 
    mutate(est_Emax = "all")
  
  r_bi_12 = reg_bitherapy_no_est(data_compound1and2 = filter_dataset_compound1and2,
                                 treatmentA_conc = "compound_1_conc",
                                 treatmentB_conc = "compound_2_conc",
                                 nls_mono_A = reg_mono_compound1_no_est_Emax,
                                 nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_22 = reg_bitherapy_common_INT(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_no_est_Emax,
                                     nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_32 = reg_bitherapy_INT_A_on_B(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_no_est_Emax,
                                     nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_42 = reg_bitherapy_INT_A_on_B_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                                treatmentA_conc = "compound_1_conc",
                                                treatmentB_conc = "compound_2_conc",
                                                nls_mono_A = reg_mono_compound1_no_est_Emax,
                                                nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_52 = reg_bitherapy_INT_A_on_B_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                              treatmentA_conc = "compound_1_conc",
                                              treatmentB_conc = "compound_2_conc",
                                              nls_mono_A = reg_mono_compound1_no_est_Emax,
                                              nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_62 = reg_bitherapy_INT_A_on_B_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                           treatmentA_conc = "compound_1_conc",
                                           treatmentB_conc = "compound_2_conc",
                                           nls_mono_A = reg_mono_compound1_no_est_Emax,
                                           nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_72 = reg_bitherapy_INT_B_on_A(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_no_est_Emax,
                                     nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_82 = reg_bitherapy_INT_B_on_A_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                                treatmentA_conc = "compound_1_conc",
                                                treatmentB_conc = "compound_2_conc",
                                                nls_mono_A = reg_mono_compound1_no_est_Emax,
                                                nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_92 = reg_bitherapy_INT_B_on_A_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                              treatmentA_conc = "compound_1_conc",
                                              treatmentB_conc = "compound_2_conc",
                                              nls_mono_A = reg_mono_compound1_no_est_Emax,
                                              nls_mono_B = reg_mono_compound2_est_Emax)
  r_bi_102 = reg_bitherapy_INT_B_on_A_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                            treatmentA_conc = "compound_1_conc",
                                            treatmentB_conc = "compound_2_conc",
                                            nls_mono_A = reg_mono_compound1_no_est_Emax,
                                            nls_mono_B = reg_mono_compound2_est_Emax)
  
  OFV_AIC_B_est_Emax = OFV_and_AIC_calculation(no_est = r_bi_12,
                                               common_INT = r_bi_22,
                                               INT_A_on_B = r_bi_32,
                                               INT_A_on_B_conc_indep = r_bi_42,
                                               INT_A_on_B_EC50_INT = r_bi_52,
                                               INT_A_on_B_H_INT = r_bi_62,
                                               INT_B_on_A = r_bi_72,
                                               INT_B_on_A_conc_indep = r_bi_82,
                                               INT_B_on_A_EC50_INT = r_bi_92,
                                               INT_B_on_A_H_INT= r_bi_102) |> 
    mutate(est_Emax = "B only")
  
  r_bi_13 = reg_bitherapy_no_est(data_compound1and2 = filter_dataset_compound1and2,
                                 treatmentA_conc = "compound_1_conc",
                                 treatmentB_conc = "compound_2_conc",
                                 nls_mono_A = reg_mono_compound1_est_Emax,
                                 nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_23 = reg_bitherapy_common_INT(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_est_Emax,
                                     nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_33 = reg_bitherapy_INT_A_on_B(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_est_Emax,
                                     nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_43 = reg_bitherapy_INT_A_on_B_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                                treatmentA_conc = "compound_1_conc",
                                                treatmentB_conc = "compound_2_conc",
                                                nls_mono_A = reg_mono_compound1_est_Emax,
                                                nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_53 = reg_bitherapy_INT_A_on_B_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                              treatmentA_conc = "compound_1_conc",
                                              treatmentB_conc = "compound_2_conc",
                                              nls_mono_A = reg_mono_compound1_est_Emax,
                                              nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_63 = reg_bitherapy_INT_A_on_B_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                           treatmentA_conc = "compound_1_conc",
                                           treatmentB_conc = "compound_2_conc",
                                           nls_mono_A = reg_mono_compound1_est_Emax,
                                           nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_73 = reg_bitherapy_INT_B_on_A(data_compound1and2 = filter_dataset_compound1and2,
                                     treatmentA_conc = "compound_1_conc",
                                     treatmentB_conc = "compound_2_conc",
                                     nls_mono_A = reg_mono_compound1_est_Emax,
                                     nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_83 = reg_bitherapy_INT_B_on_A_conc_indep(data_compound1and2 = filter_dataset_compound1and2,
                                                treatmentA_conc = "compound_1_conc",
                                                treatmentB_conc = "compound_2_conc",
                                                nls_mono_A = reg_mono_compound1_est_Emax,
                                                nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_93 = reg_bitherapy_INT_B_on_A_EC50_INT(data_compound1and2 = filter_dataset_compound1and2,
                                              treatmentA_conc = "compound_1_conc",
                                              treatmentB_conc = "compound_2_conc",
                                              nls_mono_A = reg_mono_compound1_est_Emax,
                                              nls_mono_B = reg_mono_compound2_no_est_Emax)
  r_bi_103 = reg_bitherapy_INT_B_on_A_H_INT(data_compound1and2 = filter_dataset_compound1and2,
                                            treatmentA_conc = "compound_1_conc",
                                            treatmentB_conc = "compound_2_conc",
                                            nls_mono_A = reg_mono_compound1_est_Emax,
                                            nls_mono_B = reg_mono_compound2_no_est_Emax)
  
  OFV_AIC_A_est_Emax = OFV_and_AIC_calculation(no_est = r_bi_13,
                                               common_INT = r_bi_23,
                                               INT_A_on_B = r_bi_33,
                                               INT_A_on_B_conc_indep = r_bi_43,
                                               INT_A_on_B_EC50_INT = r_bi_53,
                                               INT_A_on_B_H_INT = r_bi_63,
                                               INT_B_on_A = r_bi_73,
                                               INT_B_on_A_conc_indep = r_bi_83,
                                               INT_B_on_A_EC50_INT = r_bi_93,
                                               INT_B_on_A_H_INT= r_bi_103) |> 
    mutate(est_Emax = "A only")
  
  OFV_AIC = rbind(OFV_AIC_no_est_Emax,OFV_AIC_est_Emax,OFV_AIC_B_est_Emax,OFV_AIC_A_est_Emax)
  
  OFV_AIC_table_for_output = OFV_AIC |> 
    select(-nls_object) |>
    arrange(AIC)
  
  best_bithera_model_table = OFV_AIC |> filter(AIC == min(AIC))
  best_bithera_model_list_object = best_bithera_model_table |> pull(nls_object)
  best_bithera_model = best_bithera_model_list_object[[1]]
  best_bithera_model_final_param = best_bithera_model$m$getAllPars() 
  
  sim_bithera = sim_bitherapy(data_compound1and2 = filter_dataset_compound1and2,
                              treatmentA_conc = "compound_1_conc",
                              treatmentB_conc = "compound_2_conc",
                              nls_model = best_bithera_model)
  
  graph_bithera = function_graph_sim_bithera(data_compound1and2 = filter_dataset_compound1and2,
                                             treatmentA_conc = "compound_1_conc",
                                             treatmentB_conc = "compound_2_conc",
                                             nls_model = best_bithera_model,
                                             sim_data = sim_bithera,
                                             name = paste0("combi_",compound_1,"_",compound_2,"_",strain),
                                             filepath = paste0(file_path_bith,"/",compound_1,"_",compound_2))
  
  message(paste0("Bitherapy figure created at: ",file_path_bith,"/","combi_",compound_1,"_",compound_2,"_",strain))
  
  sim_real_conc_data = sim_effect(data_compound1and2 = filter_dataset_compound1and2,
                                  treatmentA_conc  = "compound_1_conc",
                                  treatmentB_conc  = "compound_2_conc",
                                  nls_model = best_bithera_model)
  
  graph_residuel_and_pred_obsv = function_graph_residuel_pred_obsv(data_compound1and2 = sim_real_conc_data,
                                                                   compound_1_select = compound_1,
                                                                   compound_2_select = compound_2,
                                                                   name_obs_pred = paste0("obs_vs_pred_",compound_1,"_",compound_2,"_",strain),
                                                                   name_resid = paste0("resid_",compound_1,"_",compound_2,"_",strain),
                                                                   filepath = paste0(file_path_verif)) 
  
  #all_final_params = c(final_param_atfA_est_Emax,final_param_atfA_no_est_Emax,
  #                    final_param_atfB_est_Emax,final_param_atfB_no_est_Emax,
  #                   best_bithera_model_final_param)
  
  all_final_params = 
    if(best_bithera_model_table$est_Emax[1] == "no"){
      all_final_params = 
        c(final_param_compound1_no_est_Emax,final_param_compound2_no_est_Emax,best_bithera_model_final_param)
    }
  if(best_bithera_model_table$est_Emax[1] == "all"){
    all_final_params = 
      c(final_param_compound1_est_Emax,final_param_compound2_est_Emax,best_bithera_model_final_param)
  }
  if(best_bithera_model_table$est_Emax[1] == "B only"){
    all_final_params =
      c(final_param_compound1_no_est_Emax,final_param_compound2_est_Emax,best_bithera_model_final_param)
  }
  if(best_bithera_model_table$est_Emax[1] == "A only"){
    all_final_params = 
      c(final_param_compound1_est_Emax,final_param_compound2_no_est_Emax,best_bithera_model_final_param)
  }
  nls_objects_for_output = OFV_AIC |> 
    arrange(AIC)
  
  return(list(OFV_AIC_table_for_output,
              all_final_params,
              nls_objects_for_output))
  
}

# plot function ----------------------

IPE_histogram_plotting_fct = function(data_input,
                                      compound1_select,
                                      compound2_select,
                                      strain_select,
                                      IPE_min_choice,
                                      filepath
){
  
  data = filter(data_input, compound_1 == compound1_select & compound_2 == compound2_select & strain == strain_select)
  
  MIC_compound1_var_char = as.character(data$MIC_compound_1[1])
  
  MIC_compound2_var_char = as.character(data$MIC_compound_2[1])
  
  label_y = unique(data$compound_1_conc) |>
    as.character(unique(data$compound_1_conc)) |>
    gsub(replacement = paste0("<span style='font-weight:bold; font-size:18pt'>**",MIC_compound1_var_char,"**</span>"),
         pattern = paste0("^",MIC_compound1_var_char,"$"),
         x = _)
  label_x = unique(data$compound_2_conc) |> 
    as.character(unique(data$compound_2_conc)) |>
    gsub(replacement = paste0("<span style='font-weight:bold; font-size:18pt'>**",MIC_compound2_var_char,"**</span>"),
         pattern = paste0("^",MIC_compound2_var_char,"$"),
         x = _)
  
  ggplot(data) +
    geom_col(mapping = aes(x= compound_1_conc, y= IPE,fill=as.factor(compound_2_conc)),
             position = "dodge",
             color = "black",
             size = 0.25)+
    scale_x_continuous(name = paste0(compound1_select," (mg/L)"), trans="log2",
                       breaks = (unique(data$compound_1_conc)), labels = label_y)+
    scale_y_continuous(name = "Inhibition percentage enhancement (%)",limits = c(-IPE_min_choice,100), n.breaks = (((IPE_min_choice+100)/20)+1))+
    labs(fill = paste0(compound2_select," (mg/L)"))+
    scale_fill_brewer(palette = "Set1",
                      breaks = unique(data$compound_2_conc),
                      labels = label_x)+
    ggtitle(paste0("IPE values for the ",compound1_select,"/",compound2_select," combination against ",strain_select))+
    theme_bw()+
    theme(plot.title = element_text(size = 14, hjust = 0.5, color = "black"),
          axis.title = element_text(size = 20, color = "black"),
          axis.text = element_text(size = 14, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.text = ggtext::element_markdown(size = 14, color = "black"),
          axis.text.x = ggtext::element_markdown(size = 14, color = "black"))
  
  ggsave(filename = paste0(strain_select,"_",compound1_select,"_",compound2_select,"_diff_comb_best_monoth","_",compound1_select,"_abcisse.png"),
         path = paste0(filepath,compound1_select,"_",compound2_select),
         width = 10,
         height = 10,
         create.dir = TRUE)
  
  ggplot(data) +
    geom_col(mapping = aes(x= compound_2_conc, y= IPE,fill=as.factor(compound_1_conc)),
             position = "dodge",
             color = "black",
             size = 0.25)+
    scale_x_continuous(name = paste0(compound2_select," (mg/L)"), trans="log2",
                       breaks = (unique(data$compound_2_conc)), labels = label_x)+
    scale_y_continuous(name = "Inhibition percentage enhancement (%)",limits = c(-IPE_min_choice,100), n.breaks = (((IPE_min_choice+100)/20)+1))+
    labs(fill = paste0(compound1_select," (mg/L)"))+
    scale_fill_brewer(palette = "Set1",
                      breaks = unique(data$compound_1_conc),
                      labels = label_y)+
    ggtitle(paste0("IPE values for the ",compound1_select,"/",compound2_select," combination against ",strain_select))+
    theme_bw()+
    theme(plot.title = element_text(size = 14, hjust = 0.5, color = "black"),
          axis.title = element_text(size = 20, color = "black"),
          axis.text = element_text(size = 14, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.text = ggtext::element_markdown(size = 14, color = "black"),
          axis.text.x = ggtext::element_markdown(size = 14, color = "black"))
  
  ggsave(filename = paste0(strain_select,"_",compound1_select,"_",compound2_select,"_diff_comb_best_monoth","_",compound2_select,"_abcisse.png"),
         path = paste0(filepath,compound1_select,"_",compound2_select),
         width = 10,
         height = 10,
         create.dir = TRUE)
  
  message(paste0("Diff Best Monoth figure created at: ",filepath,"/","combi_",compound1_select,"_",compound2_select,"_",strain_select))
}

RE_histogram_plotting_fct = function(data_input,
                                     compound1_select,
                                     compound2_select,
                                     strain_select,
                                     RE_max_choice,
                                     filepath
){
  
  data = filter(data_input, compound_1 == compound1_select & compound_2 == compound2_select & strain == strain_select)
  
  MIC_compound1_var_char = as.character(data$MIC_compound_1[1])
  
  MIC_compound2_var_char = as.character(data$MIC_compound_2[1])
  
  label_y = unique(data$compound_1_conc) |> 
    as.character(unique(data$compound_1_conc)) |>
    gsub(replacement = paste0("<span style='font-weight:bold; font-size:18pt'>**",MIC_compound1_var_char,"**</span>"),
         pattern = paste0("^",MIC_compound1_var_char,"$"),
         x = _)
  label_x = unique(data$compound_2_conc) |> 
    as.character(unique(data$compound_2_conc)) |>
    gsub(replacement = paste0("<span style='font-weight:bold; font-size:18pt'>**",MIC_compound2_var_char,"**</span>"),
         pattern = paste0("^",MIC_compound2_var_char,"$"),
         x = _)
  
  ggplot(data) +
    geom_col(mapping = aes(x= compound_1_conc, y= RE,fill=as.factor(compound_2_conc)),
             position = "dodge",
             color = "black",
             size = 0.25)+
    scale_x_continuous(name = paste0(compound1_select," (mg/L)"), trans="log2",
                       breaks = (unique(data$compound_1_conc)), labels = label_y)+
    scale_y_continuous(name = "Relative effect", limits = c(0,RE_max_choice+0.5), n.breaks = (RE_max_choice+1))+
    labs(fill = paste0(compound2_select," (mg/L)"))+
    scale_fill_brewer(palette = "Set1",
                      breaks = unique(data$compound_2_conc),
                      labels = label_x)+
    ggtitle(paste0("RE values for ",compound1_select,"/",compound2_select," combination against ",strain_select))+
    theme_bw()+
    theme(plot.title = element_text(size = 14, hjust = 0.5, color = "black"),
          axis.title = element_text(size = 20, color = "black"),
          axis.text = element_text(size = 14, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.text = ggtext::element_markdown(size = 14, color = "black"),
          axis.text.x = ggtext::element_markdown(size = 14, color = "black"))
  
  ggsave(filename = paste0(strain_select,"_",compound1_select,"_",compound2_select,"_diff_comb_best_monoth","_",compound1_select,"_abcisse.png"),
         path = paste0(filepath,compound1_select,"_",compound2_select),
         width = 10,
         height = 10,
         create.dir = TRUE)
  
  ggplot(data) +
    geom_col(mapping = aes(x= compound_2_conc, y= RE,fill=as.factor(compound_1_conc)),
             position = "dodge",
             color = "black",
             size = 0.25)+
    scale_x_continuous(name = paste0(compound2_select," (mg/L)"), trans="log2",
                       breaks = (unique(data$compound_2_conc)), labels = label_x)+
    scale_y_continuous(name = "Relative effect", limits = c(0,RE_max_choice+0.5), n.breaks = (RE_max_choice+1))+
    labs(fill = paste0(compound1_select," (mg/L)"))+
    scale_fill_brewer(palette = "Set1",
                      breaks = unique(data$compound_1_conc),
                      labels = label_y)+
    ggtitle(paste0("RE values for ",compound1_select,"/",compound2_select," combination against ",strain_select))+
    theme_bw()+
    theme(plot.title = element_text(size = 14, hjust = 0.5, color = "black"),
          axis.title = element_text(size = 20, color = "black"),
          axis.text = element_text(size = 14, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.text = ggtext::element_markdown(size = 14, color = "black"),
          axis.text.x = ggtext::element_markdown(size = 14, color = "black"))
  
  ggsave(filename = paste0(strain_select,"_",compound1_select,"_",compound2_select,"_diff_comb_best_monoth","_",compound2_select,"_abcisse.png"),
         path = paste0(filepath,compound1_select,"_",compound2_select),
         width = 10,
         height = 10,
         create.dir = TRUE)
  
  message(paste0("Diff Best Monoth figure created at: ",filepath,"/","combi_",compound1_select,"_",compound2_select,"_",strain_select))
}

boxplot_FICI = function(data_input,
                        compound1_select,
                        compound2_select,
                        combination_select,
                        FICI_max,
                        filepath
){
  data_plot = data_input |>
    filter(
      compound_1 == compound1_select & compound_2 == compound2_select & comb == combination_select
    ) |>
    mutate(strain_rank = dense_rank(strain)) |> 
    arrange(strain_rank)
  
  strain_number = length(unique(data_plot$strain))
  
  plot_high = strain_number
  if (strain_number < 6) {
    plot_high = 6
  } else if (strain_number < 11) {
    plot_high = 9
  } else if (strain_number > 11) {
    plot_high = 12
  } 
  
  data_for_comb_saving = data_plot |> 
    select(comb) |> 
    separate(comb,c("comp1","comp2"), sep = "/") |> 
    mutate(comb_for_save = paste(comp1, comp2, sep = "_"))
  
  comb_for_save = data_for_comb_saving$comb_for_save[1]
  
  strain_labels <- unique(data_plot$strain)
  strain_breaks_min <- min(data_plot$strain_rank) |> as.numeric()
  strain_breaks_max <- max(data_plot$strain_rank) |> as.numeric()
  
  plot = ggplot(data_plot, aes(x=FICI,y=strain_rank, group = strain))+
    ggtitle(paste0("FICI distribution for ", combination_select))+
    geom_boxplot(fill="#7AA2FF", color="black",outliers = FALSE)+
    geom_point(position = "jitter", fill = "lightblue", color = "black", pch = 21, size = 2.5)+
    geom_vline(xintercept = c(0.5,1,4), linetype = "dotted", color = "black", linewidth =1)+
    scale_x_continuous(name = "FICI values",
                       expand = c(0, 0),
                       limits = c(0, FICI_max),
                       breaks = seq(0, FICI_max, by = 0.25),
                       labels = function(x) sub("\\.?0+$", "", format(x, nsmall = 2)))+
    scale_y_continuous(breaks = strain_breaks_min:strain_breaks_max,
                       expand = c(0.01, 0.01),
                       labels = strain_labels)+
    theme_bw()+
    theme(legend.position = "top",
          axis.line.x.bottom = element_line(arrow = grid::arrow(length = unit(0.20,"cm"), type = "closed", ends = "last")),
          panel.grid.minor.x = element_line(colour = "grey92", linewidth = 0.5),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.5),
          panel.grid.minor.y = element_line(colour = "grey", linewidth = 1),
          panel.grid.major.y = element_blank(),
          plot.title =ggtext::element_markdown(size = 25, face = "bold",hjust = 0.5, color = "black"),
          axis.text.x = ggtext::element_markdown(size = 16, color = "black"),
          axis.text.y = ggtext::element_markdown(size = 16, color = "black"),
          axis.title.x = ggtext::element_markdown(size = 20, color = "black"),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks.x = element_line(seq(0, FICI_max, by = 0.25),color = "black", linewidth = 1),
          legend.title = ggtext::element_markdown(size = 20, color = "black"),
          legend.text = ggtext::element_markdown(size = 16, color = "black")
    )+
    coord_cartesian(xlim = c(0,(FICI_max)))
  
  
  ggsave(filename = paste0(comb_for_save,"_boxplot_FICI_graph.png"),
         path = paste0(filepath,compound1_select,"_",compound2_select),
         width = 15,
         height = plot_high,
         create.dir = TRUE)
  
}

find_IPE_equation = function(Etotal,
                             RE){
  
  IPE = (Etotal / RE) * (RE - 1)
}

find_RE_equation = function(Etotal,
                            IPE){
  
  RE = (IPE / (Etotal - IPE)) + 1
}

sim_IPE = function(Etotal){
  Etotal_select = Etotal
  data = expand.grid(RE = (seq(from = 0, to = 100, by = 0.01)))
  IPE_to_simulate = mutate(data, IPE = find_IPE_equation(Etotal = Etotal_select,
                                                         RE = RE),
                           Etotal = Etotal_select)
  return(IPE_to_simulate)
}

sim_RE = function(Etotal){
  Etotal_select = Etotal
  data = expand.grid(IPE = (seq(from = -100, to = 100, by = 0.01)))
  RE_to_simulate = mutate(data, RE = find_RE_equation(Etotal = Etotal_select,
                                                      IPE = IPE),
                          Etotal = Etotal_select)
  return(RE_to_simulate)
}


complementarity_RE_IPE_graph_function = function(data_input,
                                                 strain_select,
                                                 compound1_select,
                                                 compound2_select,
                                                 IPE_min_choice,
                                                 RE_max_choice,
                                                 effect_total50,
                                                 effect_total60,
                                                 effect_total70,
                                                 effect_total80,
                                                 effect_total90,
                                                 effect_total100,
                                                 filepath
){
  
  
  plot_data = filter(data_input,
                     strain == strain_select,
                     compound_1 == compound1_select,
                     compound_2 == compound2_select
  )  |> 
    mutate(
      compound2_conc_char = as.character(compound_2_conc),
      compound1_conc_char = as.character(compound_1_conc)) |> 
    mutate(conc_rank_compound1 = dplyr::dense_rank(`compound_1_conc`)-1,
           conc_rank_compound2 = dplyr::dense_rank(`compound_2_conc`)-1) |> 
    mutate(conc_rank_compound1 = as.character(conc_rank_compound1),
           conc_rank_compound2 = as.character(conc_rank_compound2)) |> 
    mutate(MIC_compound_1 = MIC_compound_1[1],
           MIC_compound1_char = as.character(MIC_compound_1),
           MIC_compound_2 = MIC_compound_2[1],
           MIC_compound2_char = as.character(MIC_compound_2))
  
  my_palette = c("#E41A1CFF","#377EB8FF","#4DAF4AFF","#984EA3FF","#FF7F00FF","gold","#A65628FF","#66C2A5FF",
                 "#B3B3B3FF", "#E5C494FF","#E78AC3FF","#BEBADAFF","black")
  
  my_shape = c(3,4,1,16,17,15,7,8,10,11,18,2)
  
  
  MIC_compound1_var_char = as.character(plot_data$MIC_compound_1[1])
  
  MIC_compound2_var_char = as.character(plot_data$MIC_compound_2[1])
  
  label_compound1_rearrange = select(plot_data,compound_1_conc,conc_rank_compound1) |> 
    arrange(conc_rank_compound1)
  
  label_compound1 = unique(label_compound1_rearrange$compound_1_conc)|> 
    as.character(unique(label_compound1_rearrange$compound_1_conc)) |>
    gsub(replacement = paste0("<span style='font-weight:bold; font-size:18pt'>**",MIC_compound1_var_char,"**</span>"),
         pattern = paste0("^",MIC_compound1_var_char,"$"),
         x = _)
  
  label_compound2_rearrange = select(plot_data,compound_2_conc,conc_rank_compound2) |> 
    arrange(conc_rank_compound2)
  
  label_compound2 = unique(label_compound2_rearrange$compound_2_conc)|> 
    as.character(unique(label_compound2_rearrange$compound_2_conc)) |>
    gsub(replacement = paste0("<span style='font-weight:bold; font-size:18pt'>**",MIC_compound2_var_char,"**</span>"),
         pattern = paste0("^",MIC_compound2_var_char,"$"),
         x = _)
    
  
  plot = ggplot(plot_data, aes(x=RE,y=IPE,color = conc_rank_compound1, shape = conc_rank_compound2))+
    geom_line(data = effect_total50,aes(x=RE,y=IPE, size = "<span style='color:white'>1</span>50%"), 
              linewidth = 0.5, linetype = "solid", color = "red",inherit.aes = FALSE)+
    geom_line(data = effect_total60,aes(x=RE,y=IPE, size = "<span style='color:white'>2</span>60%"), 
              linewidth = 0.5, linetype = "solid", color = "darkorange",inherit.aes = FALSE)+
    geom_line(data = effect_total70,aes(x=RE,y=IPE, size = "<span style='color:white'>3</span>70%"), 
              linewidth = 0.5, linetype = "solid", color = "gold2",inherit.aes = FALSE)+
    geom_line(data = effect_total80,aes(x=RE,y=IPE, size = "<span style='color:white'>4</span>80%"), 
              linewidth = 0.5, linetype = "solid", color = "darkseagreen3",inherit.aes = FALSE)+
    geom_line(data = effect_total90,aes(x=RE,y=IPE, size = "<span style='color:white'>5</span>90%"), 
              linewidth = 0.5, linetype = "solid", color = "green",inherit.aes = FALSE)+
    geom_line(data = effect_total100,aes(x=RE,y=IPE, size = "<span style='color:white'>6</span>100%"), 
              linewidth = 0.5, linetype = "solid", color = "blue",inherit.aes = FALSE)+
    geom_point(aes(color = conc_rank_compound1, shape = conc_rank_compound2),size = 3, alpha = 50)+
    scale_y_continuous(name = "Inhibition percentage enhancement (IPE)",limits = c(-100,100), 
                       n.breaks = (((IPE_min_choice+100)/20)+1))+
    scale_x_continuous(name = "Relative effect (RE)", limits = c(0,100), 
                       n.breaks = (RE_max_choice+1))+
    ggtitle(paste0("Representative data for one combination (",compound1_select,"/",compound2_select,") against one strain (",strain_select,
                   ")"))+
    labs(size = "Growth inhibition:")+
    scale_shape_manual(name = paste0(compound2_select," (mg/L):"),
                       labels = label_compound2,
                       values = my_shape)+
    scale_color_manual(name = paste0(compound1_select," (mg/L):"),
                       labels = label_compound1,
                       values = my_palette)+
    guides(size = guide_legend(order = 1),
           color = guide_legend(order = 2, override.aes = list(shape = 18)),
           shape = guide_legend(order = 3))+
    theme_bw()+
    theme(plot.title = element_text(size = 14, hjust = 0.5, color = "black"),
          axis.title = element_text(size = 20, color = "black"),
          axis.text = element_text(size = 15, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.text = ggtext::element_markdown(size = 15, color = "black"),
          axis.text.x = ggtext::element_markdown(size = 15, color = "black"))+
    coord_cartesian(xlim = c(0,RE_max_choice+0.5),ylim = c(-(IPE_min_choice+5),100))
  
  
  ggsave(paste0(compound1_select,"_",compound2_select,"_",strain_select,"_RE_IPE_complementarity.png"),
         plot = plot,
         path = paste0(filepath,"/",compound1_select,"_",compound2_select),
         width = 15,
         height = 10,
         create.dir = TRUE)
  
  message(paste0("Figure created at IPE_RE_comparisons: ",compound1_select,"/",
                 compound2_select,"/",strain_select))
}

RE_compilation = function(data_input,
                          compound1_select,
                          compound2_select,
                          combination_select,
                          filepath
){
  
  data_plot = data_input |>
    filter(
      compound_1 == compound1_select & compound_2 == compound2_select & comb == combination_select
    ) |>
    mutate(strain_rank = dense_rank(strain)) |> 
    arrange(strain_rank)
  
  strain_number = length(unique(data_plot$strain))
  
  plot_high = strain_number
  if (strain_number < 6) {
    plot_high = 6
  } else if (strain_number < 11) {
    plot_high = 9
  } else if (strain_number > 11) {
    plot_high = 12
  } 
  
  data_for_comb_saving = data_plot |> 
    select(comb) |> 
    separate(comb,c("comp1","comp2"), sep = "/") |> 
    mutate(comb_for_save = paste(comp1, comp2, sep = "_"))
  
  comb_for_save = data_for_comb_saving$comb_for_save[1]
  
  strain_labels <- unique(data_plot$strain)
  strain_breaks_min <- min(data_plot$strain_rank) |> as.numeric()
  strain_breaks_max <- max(data_plot$strain_rank) |> as.numeric()
  
  
  data_heatmap = data_plot |> 
    mutate(interval = cut(RE,
                          breaks = c(0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4,
                                     4.5, 5, 5.5, 6, 500000),
                          labels = c("[0-0.5[", "[0.5-1[", "[1-1.5[", "[1.5-2[", "[2-2.5[", "[2.5-3[",
                                     "[3-3.5[", "[3.5-4[", "[4-4.5[", "[4.5-5[", "[5-5.5[", "[5.5-6[", 
                                     ">6"),
                          including.lowest = TRUE)) |> 
    group_by(strain,strain_rank, interval) |> 
    summarise(population = n()) |> 
    mutate(percent = round((population / sum(population)) * 100,1)) |> 
    ungroup()
  
  data_heatmap_each_strain = select(data_heatmap, strain, strain_rank) |> 
    distinct()
  
  strain_number = length(unique(data_heatmap_each_strain$strain))
  
  data_plot_each_condition = data_heatmap_each_strain |> 
    bind_rows(data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,
              data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,
              data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain
    ) |> 
    mutate(interval = rep(c("[0-0.5[", "[0.5-1[", "[1-1.5[", "[1.5-2[", "[2-2.5[", "[2.5-3[",
                            "[3-3.5[", "[3.5-4[", "[4-4.5[", "[4.5-5[", "[5-5.5[", "[5.5-6[",
                            ">6"),
                          each = strain_number, lenght.out = strain_number*13))
  
  final_dataset_heatmap =  left_join(data_plot_each_condition,data_heatmap) |> 
    mutate(population = case_when(is.na(population) ~ 0, .default = population),
           percent = case_when(is.na(percent) ~ 0, .default = percent))
  
  plot = ggplot(final_dataset_heatmap, aes(x = interval, y = strain_rank, fill = percent))+
    ggtitle(paste0("RE distribution for ", combination_select))+
    geom_tile(color = "black")+  # Bordures noires
    geom_text(aes(label = paste0(percent, "%"), color = ifelse(percent == 0, "zero", "default")), size = 7)+ # Ajout du texte
    scale_color_manual(values = c("zero" = "black", "default" = "white"), guide = "none")+
    scale_fill_gradientn(colors = c("lightblue", "lightblue3", "darkblue"),
                         values = scales::rescale(c(0, 0.000001, 100)),
                         name = "Percentage of\nconcentration \ncombinations",
                         limits = c(0,100),
                         breaks = c(0,20,40,60,80,100),
                         guide = guide_colorbar(ticks.linewidth = 0.75))+
    theme_minimal()+
    scale_x_discrete(name = "Relative effect values",
                     limits = c("[0-0.5[", "[0.5-1[", "[1-1.5[", "[1.5-2[", "[2-2.5[", "[2.5-3[",
                                "[3-3.5[", "[3.5-4[", "[4-4.5[", "[4.5-5[", "[5-5.5[", "[5.5-6[",
                                ">6"),
                     position = "top")+
    scale_y_continuous(breaks = strain_breaks_min:strain_breaks_max,
                       expand = c(0.01, 0.01),
                       labels = strain_labels)+
    theme(panel.grid = element_blank(),
          legend.text = element_text(size = 16, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.key.size = unit(2,units = "cm"),
          plot.title = ggtext::element_markdown(size = 25, face = "bold",hjust = 0.5, color = "black"),
          axis.title.y = element_blank(),
          axis.text.x = element_text(size = 14, color = "black"),
          axis.text.y = element_text(size = 16, color = "black"),
          axis.title.x = element_text(size = 20, color = "black"))
  plot
  
  ggsave(filename = paste0(comb_for_save,"_RE_graph_compilation.png"),
         path = paste0(filepath,compound1_select,"_",compound2_select),
         width = 20,
         height = plot_high,
         create.dir = TRUE,
         bg = "white")
  
}

IPE_compilation = function(data_input,
                           compound1_select,
                           compound2_select,
                           combination_select,
                           filepath
){
  
  data_plot = data_input |>
    filter(
      compound_1 == compound1_select & compound_2 == compound2_select & comb == combination_select
      
    ) |>
    mutate(strain_rank = dense_rank(strain)) |> 
    arrange(strain_rank)
  
  strain_number = length(unique(data_plot$strain))
  
  plot_high = strain_number
  if (strain_number < 6) {
    plot_high = 6
  } else if (strain_number < 11) {
    plot_high = 9
  } else if (strain_number > 11) {
    plot_high = 12
  } 
  
  data_for_comb_saving = data_plot |> 
    select(comb) |> 
    separate(comb,c("comp1","comp2"), sep = "/") |> 
    mutate(comb_for_save = paste(comp1, comp2, sep = "_"))
  
  comb_for_save = data_for_comb_saving$comb_for_save[1]
  
  strain_labels <- unique(data_plot$strain)
  strain_breaks_min <- min(data_plot$strain_rank) |> as.numeric()
  strain_breaks_max <- max(data_plot$strain_rank) |> as.numeric()
  
  data_heatmap = data_plot |> 
    mutate(interval = cut(IPE,
                          breaks = c(-100,-20,-10,0,10,20,30,40,50,60,70,80,90,101),
                          labels = c("<(-20)", "[(-20)-(-10)[", "[(-10)-0[", "[0-10[", "[10-20[", "[20-30[",
                                     "[30-40[", "[40-50[", "[50-60[", "[60-70[", "[70-80[", "[80-90[", 
                                     "[90-100]"),
                          including.lowest = TRUE)) |> 
    group_by(strain,strain_rank, interval) |> 
    summarise(population = n()) |> 
    mutate(percent = round((population / sum(population)) * 100,1)) |> 
    ungroup()
  
  data_heatmap_each_strain = select(data_heatmap, strain, strain_rank) |> 
    distinct()
  
  strain_number = length(unique(data_heatmap_each_strain$strain))
  
  data_plot_each_condition = data_heatmap_each_strain |> 
    bind_rows(data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,
              data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,
              data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain,data_heatmap_each_strain
    ) |> 
    mutate(interval = rep(c("<(-20)", "[(-20)-(-10)[", "[(-10)-0[", "[0-10[", "[10-20[", "[20-30[",
                            "[30-40[", "[40-50[", "[50-60[", "[60-70[", "[70-80[", "[80-90[", 
                            "[90-100]"),
                          each = strain_number, lenght.out = strain_number*13))
  
  final_dataset_heatmap =  left_join(data_plot_each_condition,data_heatmap) |> 
    mutate(population = case_when(is.na(population) ~ 0, .default = population),
           percent = case_when(is.na(percent) ~ 0, .default = percent))
  
  plot = ggplot(final_dataset_heatmap, aes(x = interval, y = strain_rank, fill = percent))+
    ggtitle(paste0("IPE distribution for ", combination_select))+
    geom_tile(color = "black")+  # Bordures noires
    geom_text(aes(label = paste0(percent, "%"), color = ifelse(percent == 0, "zero", "default")), size = 7)+ # Ajout du texte
    scale_color_manual(values = c("zero" = "black", "default" = "white"), guide = "none")+
    scale_fill_gradientn(colors = c("lightblue", "lightblue3", "darkblue"),
                         values = scales::rescale(c(0, 0.000001, 100)),
                         name = "Percentage of\nconcentration \ncombinations",
                         limits = c(0,100),
                         breaks = c(0,20,40,60,80,100),
                         guide = guide_colorbar(ticks.linewidth = 0.75))+
    theme_minimal()+
    scale_x_discrete(name = "Inhibition percentage enhancement",
                     limits = c("<(-20)", "[(-20)-(-10)[", "[(-10)-0[", "[0-10[", "[10-20[", "[20-30[",
                                "[30-40[", "[40-50[", "[50-60[", "[60-70[", "[70-80[", "[80-90[", 
                                "[90-100]"),
                     position = "top")+
    scale_y_continuous(breaks = strain_breaks_min:strain_breaks_max,
                       expand = c(0.01, 0.01),
                       labels = strain_labels)+
    theme(panel.grid = element_blank(),
          legend.text = element_text(size = 16, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.key.size = unit(2,units = "cm"),
          plot.title = ggtext::element_markdown(size = 25, face = "bold",hjust = 0.5, color = "black"),
          axis.title.y = element_blank(),
          axis.text.x = element_text(size = 14, color = "black"),
          axis.text.y = element_text(size = 16, color = "black"),
          axis.title.x = element_text(size = 20, color = "black"))
  plot
  
  ggsave(filename = paste0(comb_for_save,"_IPE_graph_compilation.png"),
         path = paste0(filepath,compound1_select,"_",compound2_select),
         width = 20,
         height = plot_high,
         create.dir = TRUE,
         bg = "white")
  
}

RE_compilation_comb = function(data_input,
                               filepath
){
  
  data_plot = data_input |>
    mutate(comb_rank = dense_rank(comb)) |> 
    arrange(comb_rank)
  
  
  comb_number = length(unique(data_plot$comb))
  
  plot_high = comb_number
  if (comb_number < 6) {
    plot_high = 6
  } else if (comb_number < 11) {
    plot_high = 9
  } else if (comb_number > 11) {
    plot_high = 12
  } 
  
  comb_labels <- unique(data_plot$comb)
  comb_breaks_min <- min(data_plot$comb_rank) |> as.numeric()
  comb_breaks_max <- max(data_plot$comb_rank) |> as.numeric()
  
  
  data_heatmap = data_plot |> 
    mutate(interval = cut(RE,
                          breaks = c(0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4,
                                     4.5, 5, 5.5, 6, 500000),
                          labels = c("[0-0.5[", "[0.5-1[", "[1-1.5[", "[1.5-2[", "[2-2.5[", "[2.5-3[",
                                     "[3-3.5[", "[3.5-4[", "[4-4.5[", "[4.5-5[", "[5-5.5[", "[5.5-6[", 
                                     ">6"),
                          including.lowest = TRUE)) |> 
    group_by(comb,comb_rank, interval) |> 
    summarise(population = n()) |> 
    mutate(percent = round((population / sum(population)) * 100,1)) |> 
    ungroup()
  
  data_heatmap_each_comb = select(data_heatmap, comb, comb_rank) |> 
    distinct()
  
  comb_number = length(unique(data_heatmap_each_comb$comb))
  
  data_plot_each_condition = data_heatmap_each_comb |> 
    bind_rows(data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,
              data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,
              data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb
    ) |> 
    mutate(interval = rep(c("[0-0.5[", "[0.5-1[", "[1-1.5[", "[1.5-2[", "[2-2.5[", "[2.5-3[",
                            "[3-3.5[", "[3.5-4[", "[4-4.5[", "[4.5-5[", "[5-5.5[", "[5.5-6[",
                            ">6"),
                          each = comb_number, lenght.out = comb_number*13))
  
  final_dataset_heatmap =  left_join(data_plot_each_condition,data_heatmap) |> 
    mutate(population = case_when(is.na(population) ~ 0, .default = population),
           percent = case_when(is.na(percent) ~ 0, .default = percent))
  
  plot = ggplot(final_dataset_heatmap, aes(x = interval, y = comb_rank, fill = percent))+
    ggtitle(paste0("RE distribution for all comb"))+
    geom_tile(color = "black")+  # Bordures noires
    geom_text(aes(label = paste0(percent, "%"), color = ifelse(percent == 0, "zero", "default")), size = 7)+ # Ajout du texte
    scale_color_manual(values = c("zero" = "black", "default" = "white"), guide = "none")+
    scale_fill_gradientn(colors = c("lightblue", "lightblue3", "darkblue"),
                         values = scales::rescale(c(0, 0.000001, 100)),
                         name = "Percentage of\nconcentration \ncombinations",
                         limits = c(0,100),
                         breaks = c(0,20,40,60,80,100),
                         guide = guide_colorbar(ticks.linewidth = 0.75))+
    theme_minimal()+
    scale_x_discrete(name = "Relative effect values",
                     limits = c("[0-0.5[", "[0.5-1[", "[1-1.5[", "[1.5-2[", "[2-2.5[", "[2.5-3[",
                                "[3-3.5[", "[3.5-4[", "[4-4.5[", "[4.5-5[", "[5-5.5[", "[5.5-6[",
                                ">6"),
                     position = "top")+
    scale_y_continuous(breaks = comb_breaks_min:comb_breaks_max,
                       expand = c(0.01, 0.01),
                       labels = comb_labels)+
    theme(panel.grid = element_blank(),
          legend.text = element_text(size = 16, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.key.size = unit(2,units = "cm"),
          plot.title = ggtext::element_markdown(size = 25, face = "bold",hjust = 0.5, color = "black"),
          axis.title.y = element_blank(),
          axis.text.x = element_text(size = 14, color = "black"),
          axis.text.y = element_text(size = 16, color = "black"),
          axis.title.x = element_text(size = 20, color = "black"))
  plot
  
  ggsave(filename = paste0("all_comb_RE_graph_compilation.png"),
         path = paste0(filepath,"/all_comb"),
         width = 20,
         height = plot_high,
         create.dir = TRUE,
         bg = "white")
  
}

IPE_compilation_comb = function(data_input,
                                filepath
){
  
  data_plot = data_input |>
    mutate(comb_rank = dense_rank(comb)) |> 
    arrange(comb_rank)
  
  comb_number = length(unique(data_plot$comb))
  
  plot_high = comb_number
  if (comb_number < 6) {
    plot_high = 6
  } else if (comb_number < 11) {
    plot_high = 9
  } else if (comb_number > 11) {
    plot_high = 12
  } 
  
  comb_labels <- unique(data_plot$comb)
  comb_breaks_min <- min(data_plot$comb_rank) |> as.numeric()
  comb_breaks_max <- max(data_plot$comb_rank) |> as.numeric()
  
  data_heatmap = data_plot |> 
    mutate(interval = cut(IPE,
                          breaks = c(-100,-20,-10,0,10,20,30,40,50,60,70,80,90,101),
                          labels = c("<(-20)", "[(-20)-(-10)[", "[(-10)-0[", "[0-10[", "[10-20[", "[20-30[",
                                     "[30-40[", "[40-50[", "[50-60[", "[60-70[", "[70-80[", "[80-90[", 
                                     "[90-100]"),
                          including.lowest = TRUE)) |> 
    group_by(comb,comb_rank, interval) |> 
    summarise(population = n()) |> 
    mutate(percent = round((population / sum(population)) * 100,1)) |> 
    ungroup()
  
  data_heatmap_each_comb = select(data_heatmap, comb, comb_rank) |> 
    distinct()
  
  comb_number = length(unique(data_heatmap_each_comb$comb))
  
  data_plot_each_condition = data_heatmap_each_comb |> 
    bind_rows(data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,
              data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,
              data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb,data_heatmap_each_comb
    ) |> 
    mutate(interval = rep(c("<(-20)", "[(-20)-(-10)[", "[(-10)-0[", "[0-10[", "[10-20[", "[20-30[",
                            "[30-40[", "[40-50[", "[50-60[", "[60-70[", "[70-80[", "[80-90[", 
                            "[90-100]"),
                          each = comb_number, lenght.out = comb_number*13))
  
  final_dataset_heatmap =  left_join(data_plot_each_condition,data_heatmap) |> 
    mutate(population = case_when(is.na(population) ~ 0, .default = population),
           percent = case_when(is.na(percent) ~ 0, .default = percent))
  
  plot = ggplot(final_dataset_heatmap, aes(x = interval, y = comb_rank, fill = percent))+
    ggtitle(paste0("IPE distribution for all comb"))+
    geom_tile(color = "black")+  # Bordures noires
    geom_text(aes(label = paste0(percent, "%"), color = ifelse(percent == 0, "zero", "default")), size = 7)+ # Ajout du texte
    scale_color_manual(values = c("zero" = "black", "default" = "white"), guide = "none")+
    scale_fill_gradientn(colors = c("lightblue", "lightblue3", "darkblue"),
                         values = scales::rescale(c(0, 0.000001, 100)),
                         name = "Percentage of\nconcentration \ncombinations",
                         limits = c(0,100),
                         breaks = c(0,20,40,60,80,100),
                         guide = guide_colorbar(ticks.linewidth = 0.75))+
    theme_minimal()+
    scale_x_discrete(name = "Inhibition percentage enhancement",
                     limits = c("<(-20)", "[(-20)-(-10)[", "[(-10)-0[", "[0-10[", "[10-20[", "[20-30[",
                                "[30-40[", "[40-50[", "[50-60[", "[60-70[", "[70-80[", "[80-90[", 
                                "[90-100]"),
                     position = "top")+
    scale_y_continuous(breaks = comb_breaks_min:comb_breaks_max,
                       expand = c(0.01, 0.01),
                       labels = comb_labels)+
    theme(panel.grid = element_blank(),
          legend.text = element_text(size = 16, color = "black"),
          legend.title = element_text(size = 20, color = "black"),
          legend.key.size = unit(2,units = "cm"),
          plot.title = ggtext::element_markdown(size = 25, face = "bold",hjust = 0.5, color = "black"),
          axis.title.y = element_blank(),
          axis.text.x = element_text(size = 14, color = "black"),
          axis.text.y = element_text(size = 16, color = "black"),
          axis.title.x = element_text(size = 20, color = "black"))
  plot
  
  ggsave(filename = paste0("all_comb_IPE_graph_compilation.png"),
         path = paste0(filepath,"/all_comb"),
         width = 20,
         height = plot_high,
         create.dir = TRUE,
         bg = "white")
  
}

# User Interface ----------------------

ui <- {bslibdash::dashboardPage(
  theme = bs_theme(preset = "shiny"),
  
  header = dashboardHeader(title = "CombiEvaluation v1.0"),
  
  # main menu
  sidebar = bslibdash::dashboardSidebar(
    sidebarMenu(
      menuItem(text = div(style = "font-size:15px;",
                          "Presentation"), 
               tabName = "tab_presentation", 
               icon = icon("home")),
      menuItem(text = div(style = "font-size:15px; white-space: normal;",
                          "Combination of",
                          tags$br(),
                          "two compounds"),
               tabName = "tab_2comp", 
               icon = icon("cogs")),
      menuItem(text = div(style = "font-size:15px;",
                          "Compounds",
                          tags$br(),
                          "interaction"), 
               tabName = "tab_param_analysis", 
               icon = icon("project-diagram"))
    )
  ),
  
  # each menus components
  body = bslibdash::dashboardBody(
    tabItems(
      
      # presentation menu
      tabItem(
        tabName = "tab_presentation",
        bslib::page_fluid(
          layout_columns(
            card(
              card_header("Welcome, users!", 
                          style = "font-size: 20px;background-color: #258ec7;color: white"),
              div(style = "font-size:15px;",
                  tags$p(align = "center",
                         "Welcome to CombiEvaluation app!",
                         br(),    br(),
                         "The R-Shiny application to determine IPE and RE of your checkerboards"),
                  br(),
                  "The app currently supports checkerboards data for combinations of two compounds",
                  br(),    br(),
                  "For any suggestions, feedback, bug reports, please contact us through email or any 
                other mean by clicking on the relevent icon in the 'Contributors' box (on the right)",
                  br(),    br(),
                  "To cite this application : A DEFINIR",
                  br(),    br(),
                  "This software is free and open-source, distributed under the French
                government open licence version 2. See the full license on github"
              )
            ),
            card(
              card_header("Contributors", 
                          style = "font-size: 20px; background-color: #258ec7;color: white"),
              div(style = "font-size:15px;",
                  tags$p(
                    "Main developper and maintainer :",
                    br(),    br(),
                    "Adrien Baillod",
                    tags$a(
                      href = "adrien.baillod@univ-poitiers.fr",
                      title = "mail_AB",
                      target = "_blank",
                      rel = "noopener noreferrer",
                      icon("envelope")
                    ),
                    tags$a(
                      href = "https://orcid.org/0009-0008-7809-1156",
                      title = "orcid",
                      target = "_blank",
                      rel = "noopener noreferrer",
                      icon("orcid")
                    ),
                    tags$a(
                      href = "https://www.linkedin.com/in/adrien-baillod-944749225",
                      title = "linkedin",
                      target = "_blank",
                      rel = "noopener noreferrer",
                      icon("linkedin")
                    ),
                    br(),    br(),
                    "Testers and advisors:",
                    br(),    br(),
                    "Vincent Aranzana-Climent",
                    tags$a(
                      href = "vincent.aranzana.climent@univ-poitiers.fr",
                      title = "mail_VAC",
                      target = "_blank",
                      rel = "noopener noreferrer",
                      icon("envelope")
                    ),
                    tags$a(
                      href = "https://orcid.org/0000-0002-1258-8054",
                      title = "orcid",
                      target = "_blank",
                      rel = "noopener noreferrer",
                      icon("orcid")
                    ),
                    br(),
                    "Kevin Brunet",
                    tags$a(
                      href = "kevin.brunet@univ-poitiers.fr",
                      title = "mail_KB",
                      target = "_blank",
                      rel = "noopener noreferrer",
                      icon("envelope")
                    ),
                    tags$a(
                      href = "https://orcid.org/0000-0001-7017-5840",
                      title = "orcid",
                      target = "_blank",
                      rel = "noopener noreferrer",
                      icon("orcid"),
                      br(),
                      div(style = "text-align:center;",
                          tags$a(
                            href = "https://phar.labo.univ-poitiers.fr",
                            tags$img(src = "https://phar.labo.univ-poitiers.fr/wp-content/uploads/sites/258/2026/03/Logo-U1070-sans-fond-texte-EN.png", 
                                     height = 150, width = 226),
                            br(),    br()
                          )
                      )
                    )
                  )
              )
            )
          ),
          layout_columns(
            card(
              card_header("Quick-start guide !", 
                          style = "font-size: 20px;background-color: #258ec7;color: white"),
              div(style = "font-size:15px;",
                  tags$p("Here is a quick explanation of how to use this application to analyse 
                     your checkerboards assays.",
                         br(),    br(),
                         "1. Organize your data within 8 columns named strain, replicate, compound_1, 
                     compound_2, OD, compound_1_conc, compound_2_conc, microorganism",
                         br(),    br(),
                         "2. In the top left menu, click on Combination of two compounds button",
                         br(),    br(),
                         "3. Drop your data within the Upload data rectangle and continue to step 2",
                         br(),    br(),
                         "4. Follow each steps of analysis to generate plots",
                         br(),    br(),
                         "5. Define the interaction between your compounds based on the modelisation using the table
                         available in the top left left Compounds interaction button",
                         br(),    br(),
                  )
              )
            )
          )
        )
      ),
      
      # 2 combination analysis menu
      tabItem(
        tabName = "tab_2comp",
        bslib::page_sidebar(
          useWaiter(),
          theme = bs_theme(preset = "shiny"),
          sidebar = sidebar(title = NULL,
                            position = "left",
                            width = 350,
                            card(
                              card_header("Step 1: Select folder to save figures and upload data", 
                                          style = "font-size: 15px;background-color: #258ec7;color: white"),
                              shinyDirButton(id = "Btn_GetFolder",label =  "Choose a folder for save" ,
                                             title = "Please select a folder:", multiple = FALSE,
                                             buttonType = "default", class = NULL),
                              fileInput(inputId = "select",
                                        label = "Upload Data",
                                        buttonLabel = "Browse...",
                                        placeholder = "No file selected",
                                        accept = c(
                                          "text/csv",
                                          "text/comma-separated-values,text/plain",
                                          ".csv",".xlsx"
                                        ))
                            ),
                            card(
                              card_header("Step 2: Dataset generation", 
                                          style = "font-size: 15px;background-color: #258ec7;color: white"),
                              uiOutput("MIC_choose"),
                              uiOutput("action_ui"),
                              uiOutput("obs_1"),
                              uiOutput("action_dwld")),
                            card(
                              card_header("Step 3: Modelling", 
                                          style = "font-size: 15px;background-color: #258ec7;color: white"),
                              uiOutput("action2_ui"),
                              uiOutput("obs_2"),
                              uiOutput("action2_ui_dwld")
                            ),
                            card(
                              card_header("Step 4: Indices calculation", 
                                          style = "font-size: 15px;background-color: #258ec7;color: white"),
                              uiOutput("choice_ui"),
                              uiOutput("action3_ui"),
                              uiOutput("obs_3"),
                              uiOutput("action3_ui_dwld")
                            ),card(
                              card_header("Step 5: Plot generation", 
                                          style = "font-size: 15px;background-color: #258ec7;color: white"),
                              uiOutput("graph_ui"),
                              htmlOutput("advice_ui"),
                              uiOutput("action4_ui"),
                              uiOutput("obs_4")
                              
                            )
          ),
          textOutput("save_file"),
          textOutput("file_title"),
          tableOutput("file"),
          textOutput("measure_title"),
          tableOutput("measure"),
          textOutput("index_title"),
          tableOutput("index"),
          textOutput("graph_title"),
          fluidRow(
            column(6, 
                   textOutput("IPE_histo_txt"),
                   imageOutput("IPE_histo_img", height = "auto")
            ),
            column(6, 
                   textOutput("RE_histo_txt"),
                   imageOutput("RE_histo_img", height = "auto")
            )
          ),
          fluidRow(
            column(6, 
                   textOutput("IPE_compil_txt"),
                   imageOutput("IPE_compil_img", height = "auto")
            ),
            column(6, 
                   textOutput("RE_compil_txt"),
                   imageOutput("RE_compil_img", height = "auto")
            )
          ),
          fluidRow(
            column(6, 
                   textOutput("IPE_and_RE_txt"),
                   imageOutput("IPE_and_RE_img", height = "auto")
            ),
            column(6, 
                   textOutput("FICI_boxplot_txt"),
                   imageOutput("FICI_boxplot_img", height = "auto")
            )
          )
        )
      ),
      # 3 model parameters analysis menu
      tabItem(
        tabName = "tab_param_analysis",
        bslib::page_fluid(
          tags$p(style = "font-size:17px;",
                 "INT value represent the main parameter to define the interaction between compounds.",
                 br(),
                 "INT values are included between -1 and ∞, negative values indicates potentation, 
                 0 no interaction and postive values inhibition or antagonism.",
                 br(),  br(),
                 "The following table illustrates you how to interpret interaction between compounds
          based on the selected model and the estimated INT parameter using CombiEvaluation"),
          tags$table(
            style = "width: 100%;",
            tags$thead(
              style = "font-size: 15px;background-color: #258ec7;color: white",
              tags$tr(
                tags$th(style = "padding: 5px; border: 1px solid #000000; text-align: center;",
                        "Model name"),
                tags$th(style = "padding: 5px; border: 1px solid #000000; text-align: center;",
                        "INT value"),
                tags$th(style = "padding: 5px; border: 1px solid #000000; text-align: center;", 
                        "Meaning")
              )
            ),
            tags$tbody(
              tags$tr(
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "no_est"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "0"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "No interaction between compounds")
              ),
              tags$tr(
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "common_INT"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "Negative",br(),br(),"Positive"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "Synergy",br(),br(),"Antagonism")
              ),
              tags$tr(
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "INT_A_on_B",br(),"INT_A_on_B_conc_indep,",br(),
                        " INT_A_on_B_EC50_INT",br(),"INT_A_on_B_H_INT"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "Negative",br(),br(),"Positive"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "Potentiation of compound 2 effect by compound 1",br(),br(),
                        "Inhibition of compound 2 by compound 1")
              ),
              tags$tr(
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "INT_B_on_A",br(),"INT_B_on_A_conc_indep,",br(),
                        " INT_B_on_A_EC50_INT",br(),"INT_B_on_A_H_INT"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "Negative",br(),br(),"Positive"),
                tags$td(style = "padding: 10px; border: 1px solid #000000;",
                        "Potentiation of compound 1 effect by compound 2",br(),br(),
                        "Inhibition of compound 1 by compound 2")
              )
            )
          )
        )
      )
    )
  )
)
}

# Server logic ----------------------

server <- function(input, output) {
  
  #step 1:
  volumes = getVolumes()()
  
  shinyDirChoose(input, "Btn_GetFolder",
                 roots = volumes)
  
  file_selected_path <- eventReactive(input$Btn_GetFolder,{  
    if(!is.null(input$Btn_GetFolder)){
      file_selected<-parseDirPath(volumes, input$Btn_GetFolder)
    }
  })
  
  output$save_file <- renderText({
    req(file_selected_path())
    paste("Location where plots will be saved:", file_selected_path())
  })
  
  
  #step 2: 
  df_raw <- eventReactive(input$select, {
    req(input$select)
    file <- input$select$datapath
    ext <- tools::file_ext(input$select$name)
    
    if (ext == "csv") {
      read.csv(file)} 
    else if(ext ==  "xlsx") {
      read_excel(file, sheet = 1)}
    
    
  })
  
  df_compound <- eventReactive(input$select, {
    req(df_raw())
    df1 <- data.frame(compound = unique(df_raw()$compound_1))
    df2 <- data.frame(compound = unique(df_raw()$compound_2))
    
    bind_rows(df1, df2) |> 
      distinct()
  })
  
  
  output$MIC_choose <- renderUI({
    req(df_compound(), file_selected_path())
    
    compounds <- df_compound()$compound
    
    tagList(
      lapply(compounds, function(comp) {
        
        selectInput(
          inputId = comp,
          label = paste("MIC definition for", comp),
          choices = list("Select an option..." = "","none", "50% inhibition","90% inhibition")
        )
        
      })
    )
  }) 
  
  output$action_ui <- renderUI({
    req(df_compound(), file_selected_path())
    
    compounds <- df_compound()$compound
    
    all_selected <- all(sapply(compounds, function(comp) {
      val <- input[[comp]]
      !is.null(val) && val != ""
    }))
    
    req(all_selected)
    
    actionButton(inputId = "action",
                 label = "Start dataset generation",
                 icon = icon("play"))
  })
  
  
  
  df_mean <- eventReactive(input$action, {
    req(input$action)
    
    waiter_show(
      html = tagList(
        spin_fading_circles(),
        "Analysis running..."),
      color = "#7893C2")
    on.exit(waiter_hide(), add = TRUE)
    
    df_raw() |> 
      summarise(
        CP_mean = mean(OD[compound_1_conc == 0 & compound_2_conc == 0 & microorganism == TRUE], na.rm = TRUE),
        CN_mean = mean(OD[compound_1_conc == 0 & compound_2_conc == 0 & microorganism == FALSE], na.rm = TRUE),
        .by = c("strain", "replicate","compound_1","compound_2")
      )
  })
  
  
  df_percent_inhib <- eventReactive(input$action, {
    req(input$action)
    left_join(df_raw(), df_mean()) |> 
      mutate(percent_inhibition = 1-((OD-CN_mean)/(CP_mean-CN_mean))) |> 
      filter(microorganism == TRUE) |> 
      mutate(percent_inhibition = case_when(percent_inhibition < 0 ~ 0,
                                            .default = percent_inhibition)) |> 
      filter(!(compound_1_conc == 0 & compound_2_conc == 0))
  })
  
  df_choice <- eventReactive(input$action,{
    req(df_compound())
    
    comps <- df_compound()$compound
    
    tibble(
      compound = comps,
      MIC_choice = sapply(comps, function(comp) input[[comp]])
    )
  })
  
  df_final <- eventReactive(input$action, {
    req(df_choice(),df_percent_inhib())
    
    df_user_choice <- df_choice()
    
    df <- df_percent_inhib() |> 
      left_join(df_user_choice, by = c("compound_1" = "compound")) |> 
      rename(MIC_def_compound_1 = MIC_choice) |> 
      left_join(df_user_choice, by = c("compound_2" = "compound")) |> 
      rename(MIC_def_compound_2 = MIC_choice) |> 
      group_by(strain, replicate,compound_1,compound_2) |> 
      mutate(MIC_compound_1 = case_when(
        percent_inhibition >= 0.9 & compound_2_conc == 0 & MIC_def_compound_1 == "90% inhibition" ~ compound_1_conc,
        percent_inhibition >= 0.5 & compound_2_conc == 0 & MIC_def_compound_1 == "50% inhibition" ~ compound_1_conc,
        MIC_def_compound_1 == "none" ~ NA,
        .default = NA)) |>
      mutate(MIC_compound_2 = case_when(
        percent_inhibition >= 0.9 & compound_1_conc == 0 & MIC_def_compound_2 == "90% inhibition" ~ compound_2_conc,
        percent_inhibition >= 0.5 & compound_1_conc == 0 & MIC_def_compound_2 == "50% inhibition" ~ compound_2_conc,
        MIC_def_compound_2 == "none" ~ NA,
        .default = NA)) |> 
      mutate(MIC_compound_1 = min(MIC_compound_1,na.rm=T),
             MIC_compound_2 = min(MIC_compound_2,na.rm=T)) |>
      ungroup() |> 
      mutate(compound_1_conc = round(compound_1_conc, digits = 4),
             compound_2_conc = round(compound_2_conc, digits = 4),
             MIC_compound_1 = round(MIC_compound_1, digits = 4),
             MIC_compound_2 = round(MIC_compound_2, digits = 4)
             )
  })
  
  output$downloadData <- downloadHandler(
    filename = function() {
      name <- gsub("\\.csv$", "", input$select$name)
      paste0("modified_",name, ".csv", sep = "")
    },
    content = function(file) {
      write.csv(df_final(), file, row.names = FALSE)
    }
  )
  
  output$obs_1 <- renderUI({
    req(df_final())
    
    numericInput(inputId = "obs",
                 label = "Number of concentration combination to display:", 
                 value = 1)
  })
  
  output$action_dwld <- renderUI({
    req(df_final())
    
    downloadButton(outputId = "downloadData",
                   label = "Download dataset")
  })
  
  output$file <- renderTable({
    req(df_final(), input$obs)
    head(df_final(), n = input$obs)
  })
  
  output$file_title <- renderText({
    req(df_final(), input$obs)
    "Dataset:"
  })
  
  #step 3:
  
  output$action2_ui <- renderUI({
    req(input$action)
    
    if (input$action > 0) {
      actionButton(inputId = "action2",
                   label = "Start modelling",
                   icon = icon("play"))
      
    }
  })
  
  
  analysis <- eventReactive(input$action2, {
    req(df_final())
    df_final() |> dplyr::select(strain, compound_1, compound_2) |> distinct()
  })
  
  full_OFV_best_combi <- eventReactive(input$action2, {
    req(analysis())
    
    waiter_show(
      html = tagList(
        spin_fading_circles(),
        "Modelling..."),
      color = "#7893C2")
    on.exit(waiter_hide(), add = TRUE)
    
    pmap(.l = analysis(),
         safely(.f = ~full_analysis(dataset = df_final(),
                                    strain = ..1,
                                    compound_1 = ..2,
                                    compound_2 = ..3,
                                    file_path_monoth = paste0(file_selected_path(),"/modelling/figures_model_monotherapy") ,
                                    file_path_bith = paste0(file_selected_path(),"/modelling/figures_model_bitherapy"),
                                    file_path_verif = paste0(file_selected_path(),"/modelling")
         )))
  })
  
  data_analysis <- eventReactive(input$action2, {  
    req(full_OFV_best_combi())
    tibble(
      result = map(full_OFV_best_combi(), "result"),
      error = map(full_OFV_best_combi(), "error")) |>  
      mutate(
        OFV_1 = map(result, ~ .x[[1]]),
        parameters = map(result, ~ .x[[2]]),
        nls_table = map(result, ~ .x[[3]])
      ) |>  
      bind_cols(analysis())
  })
  
  
  results_final_ofv_per_model_with_nls <- eventReactive(input$action2, {
    req(data_analysis())
    data_analysis() |>
      filter(!map_lgl(result, is.null)) |> 
      mutate(nls_table = map(nls_table, function(x)
        slice(x, 1))) |>
      select(-result, -error, -OFV_1) |>
      unnest_wider(nls_table) |>
      unnest_wider(parameters)
  })
  
  results_for_parameters <- eventReactive(input$action2, {
    req(results_final_ofv_per_model_with_nls())
    results_final_ofv_per_model_with_nls() |> 
      select(-OFV,-AIC,-nls_object) |> 
      relocate(strain,compound_1,compound_2,est_Emax,model) |> 
      mutate(logEC50_A = exp(logEC50_A),
             logEC50_B = exp(logEC50_B)) |> 
      (\(df) {
        if (!"Emax_A" %in% names(df)) df$Emax_A <- NA
        if (!"Emax_B" %in% names(df)) df$Emax_B <- NA
        df
      })() |> 
      mutate(Emax_B = case_when(is.na(Emax_B) ~ 1,
                                .default = Emax_B),
             Emax_A = case_when(is.na(Emax_A) ~ 1,
                                .default = Emax_A))
  })
  
  
  output$downloadData2 <- downloadHandler(
    filename = function() {
      name <- gsub("\\.csv$", "", input$select)
      paste0(name, "_model_parameter.csv", sep = "")
    },
    content = function(measure) {
      write.csv(results_for_parameters(), measure, row.names = FALSE)
    }
  )
  
  output$obs_2 <- renderUI({
    req(results_for_parameters())
    
    numericInput(inputId = "obs_2",
                 label = "Number of condition to display:", 
                 value = 5)
  })
  
  output$action2_ui_dwld <- renderUI({
    req(results_for_parameters())
    
    downloadButton(outputId = "downloadData2",
                   label = "Download model parameters")
  })
  
  output$measure <- renderTable({
    req(results_for_parameters(), input$obs_2)
    head(results_for_parameters(), n = input$obs_2)
  })
  
  output$measure_title <- renderText({
    req(results_for_parameters(), input$obs_2)
    "Model parameters:"
  })
  
  #step 4:
  
  output$choice_ui <- renderUI({
    req(input$action2)
    
    if (input$action2 > 0) {
      checkboxGroupInput(inputId = "checkGroup",
                         label = "Choose a variable to dysplay",
                         choices = list("IPE", "RE", "FICI"))
    }
  })
  
  output$action3_ui <- renderUI({
    req(input$action2)
    
    if (input$action2 > 0) {
      actionButton(inputId = "action3",
                   label = "Start analysis",
                   icon = icon("play"))
    }
  })
  
  
  parameter_and_nlsobject_dataset <- eventReactive(input$action3, {
    req(results_final_ofv_per_model_with_nls(),df_final())
    
    waiter_show(
      html = tagList(
        spin_fading_circles(),
        "Analysis running..."),
      color = "#7893C2")
    on.exit(waiter_hide(), add = TRUE)
    
    left_join(results_final_ofv_per_model_with_nls(), df_final()) |> 
      rename(logEC50_Int_BA = any_of("EC50_Int_BA"),
             logEC50_Int_AB = any_of("EC50_Int_AB")) |>
      mutate(across(any_of(c("logEC50_Int_BA", "logEC50_Int_AB","logEC50_A","logEC50_B")),
                    ~ exp(.x),
                    .names = "{sub('log', '', .col)}")) |> 
      (\(df) {
        if (!"Emax_A" %in% names(df)) df$Emax_A <- NA
        if (!"Emax_B" %in% names(df)) df$Emax_B <- NA
        df
      })() |> 
      mutate(Emax_B = case_when(is.na(Emax_B) ~ 1,
                                .default = Emax_B),
             Emax_A = case_when(is.na(Emax_A) ~ 1,
                                .default = Emax_A))
  })
  
  effect_dataset <- eventReactive(input$action3, {
    req(parameter_and_nlsobject_dataset())
    
    waiter_show(
      html = tagList(
        spin_fading_circles(),
        "Analysis running..."),
      color = "#7893C2")
    on.exit(waiter_hide(), add = TRUE)
    
    parameter_and_nlsobject_dataset() |> group_by(strain, compound_1, compound_2) |> distinct() |> 
      mutate(effect_1 = E_mono_A(C_A = compound_1_conc,H_A = H_A, EC50_A = EC50_A, Emax_A = Emax_A)) |> 
      mutate(effect_2 = E_mono_B(C_B = compound_2_conc,H_B = H_B, EC50_B = EC50_B, Emax_B = Emax_B)) |> 
      ungroup() |> 
      group_by(strain, compound_1, compound_2, compound_1_conc, compound_2_conc) |> 
      mutate(effect_1_and_2 = predict(nls_object[[1]][[1]],newdata=list(C_A = compound_1_conc, C_B = compound_2_conc)) |> unique()) |> 
      ungroup() |> 
      select(-any_of(c("logEC50_A","H_A","logEC50_B","INT","logEC50_Int_BA","logEC50_Int_AB","H_Int_AB","H_Int_BA","model","OFV",
                       "AIC","nls_object","OD","CP_mean","CN_mean","EC50_A","EC50_B","EC50_Int_BA","EC50_Int_AB","H_B","microorganism")))
  })
  
  dataset_total <- eventReactive(input$action3, {
    req(effect_dataset())
    
    waiter_show(
      html = tagList(
        spin_fading_circles(),
        "Analysis running..."),
      color = "#7893C2")
    on.exit(waiter_hide(), add = TRUE)
    
    clean_dataset <- effect_dataset() |> 
      filter(compound_1_conc != 0 & compound_2_conc != 0) |> 
      select(-any_of(c("Emax_A","Emax_B","est_Emax")))
    
    if("IPE" %in% input$checkGroup){
      clean_dataset <- clean_dataset |>  
        rowwise() |> 
        mutate(IPE = (effect_1_and_2 - max(effect_1,effect_2))*100) |> 
        ungroup()} else{clean_dataset <- clean_dataset}
    
    if("RE" %in% input$checkGroup){
      clean_dataset <- clean_dataset |> 
        rowwise() |> 
        mutate(RE = effect_1_and_2 / max(effect_1,effect_2)) |> 
        ungroup()} else{clean_dataset <- clean_dataset}
    
    if("FICI" %in% input$checkGroup){
      clean_dataset <- clean_dataset |> 
        mutate(FICI_calculation = MIC_def_compound_1 == MIC_def_compound_2 & 
                 MIC_def_compound_1 != "none" & MIC_compound_1 != Inf & MIC_compound_2 != Inf) |> 
        group_by(strain,replicate,compound_1,compound_2) |>
        mutate(efficient_comb = (case_when(
          FICI_calculation & MIC_def_compound_1 == "90% inhibition" ~ percent_inhibition > 0.9,
          FICI_calculation & MIC_def_compound_1 == "50% inhibition" ~ percent_inhibition > 0.5,
          FICI_calculation == FALSE ~ NA
        ))) |>
        group_by(strain,replicate,compound_1,compound_2,compound_1_conc) |> 
        mutate(stair_well = efficient_comb & (compound_2_conc == min(compound_2_conc[efficient_comb], na.rm = TRUE))) |> 
        ungroup() |> 
        group_by(strain,replicate,compound_1,compound_2,compound_2_conc) |> 
        mutate(
          stair_well = (efficient_comb & (compound_1_conc == min(compound_1_conc[efficient_comb], na.rm = TRUE))) | stair_well) |> 
        ungroup() |> 
        group_by(strain,replicate,compound_1,compound_2) |>
        mutate(
          stair_well = case_when(
            stair_well == TRUE &
              compound_1_conc == min(compound_1_conc) &
              compound_2_conc != min(compound_2_conc[compound_1_conc == min(compound_1_conc) & stair_well == TRUE]) ~ FALSE,
            .default = stair_well)
        ) |> 
        ungroup() |>
        group_by(strain,replicate,compound_1,compound_2) |>
        mutate(
          stair_well = case_when(
            stair_well == TRUE &
              compound_2_conc == min(compound_2_conc) &
              compound_1_conc != min(compound_1_conc[compound_2_conc == min(compound_2_conc) & stair_well == TRUE]) ~ FALSE,
            .default = stair_well)
        ) |> 
        ungroup() |>
        mutate(plate_colors = case_when(efficient_comb == TRUE & stair_well == FALSE ~ "efficient comb",
                                        efficient_comb == TRUE & stair_well == TRUE ~ "stair well",
                                        efficient_comb == FALSE & stair_well == FALSE ~ "unefficient comb",
                                        efficient_comb == FALSE & stair_well == TRUE ~ "D")) |> 
        mutate(FICI = if_else(
          FICI_calculation & stair_well,
          (compound_1_conc / MIC_compound_1) + (compound_2_conc / MIC_compound_2),
          NA
        ))
      } else{clean_dataset <- clean_dataset}
  })
  
  dataset_dwld <- eventReactive(input$action3, {
    req(dataset_total())
    
    dataset_dwld <- dataset_total() |> 
      select(-any_of(c("effect_1","effect_2","effect_1_and_2","efficient_comb","stair_well","plate_colors","FICI_calculation")))
    
  })
  
  output$downloadData3 <- downloadHandler(
    filename = function() {
      name <- gsub("\\.csv$", "", input$select)
      paste0(name, "_indices.csv", sep = "")
    },
    content = function(measure) {
      write.csv(dataset_dwld(), measure, row.names = FALSE)
    }
  )
  
  output$obs_3 <- renderUI({
    req(dataset_dwld())
    
    numericInput(inputId = "obs_3",
                 label = "Number of conditions to display:", 
                 value = 5)
  })
  
  output$action3_ui_dwld <- renderUI({
    req(dataset_dwld())
    
    downloadButton(outputId = "downloadData3",
                   label = "Download indices")
  })
  
  output$index <- renderTable({
    req(dataset_dwld(), input$obs_3)
    head(dataset_dwld(), n = input$obs_3)
  })
  
  output$index_title <- renderText({
    req(dataset_dwld(), input$obs_3)
    "Indices:"
  })
  
  #step 5:
  
  output$graph_title <- renderText({
    req(dataset_dwld(), input$obs_3)
    "Plots example:"
  })
  
  
  output$IPE_histo_txt <- renderText({
    req(dataset_dwld(), input$obs_3)
    "1. IPE histogram exemple"
  })
  
  output$RE_histo_txt <- renderText({
    req(dataset_dwld(), input$obs_3)
    "2. RE histogram exemple"
  })
  
  output$IPE_histo_img <- renderImage({
    req(dataset_dwld(), input$obs_3)
    list(src = "www/IPE_histo_example.png", width = "100%", height = "auto")
  }, deleteFile = FALSE)
  
  output$RE_histo_img <- renderImage({
    req(dataset_dwld(), input$obs_3)
    list(src = "www/RE_histo_example.png", width = "100%", height = "auto")
  }, deleteFile = FALSE)
  
  output$IPE_compil_txt <- renderText({
    req(dataset_dwld(), input$obs_3)
    "3. IPE compilation exemple"
  })
  
  output$RE_compil_txt <- renderText({
    req(dataset_dwld(), input$obs_3)
    "4. RE compilation exemple"
  })
  
  output$IPE_compil_img <- renderImage({
    req(dataset_dwld(), input$obs_3)
    list(src = "www/IPE_compil_example.png", width = "100%", height = "auto")
  }, deleteFile = FALSE)
  
  output$RE_compil_img <- renderImage({
    req(dataset_dwld(), input$obs_3)
    list(src = "www/IPE_compil_example.png", width = "100%", height = "auto")
  }, deleteFile = FALSE)
  
  output$IPE_and_RE_txt <- renderText({
    req(dataset_dwld(), input$obs_3)
    "5. IPE in function of RE exemple"
  })
  
  output$FICI_boxplot_txt <- renderText({
    req(dataset_dwld(), input$obs_3)
    "6. FICI boxplot exemple"
  })
  
  output$IPE_and_RE_img <- renderImage({
    req(dataset_dwld(), input$obs_3)
    list(src = "www/IPE_RE_complementarity_example.png", width = "100%", height = "auto")
  }, deleteFile = FALSE)
  
  output$FICI_boxplot_img <- renderImage({
    req(dataset_dwld(), input$obs_3)
    list(src = "www/FICI_boxplot_example.png", width = "100%", height = "auto")
  }, deleteFile = FALSE)
  
  output$graph_ui <- renderUI({
    req(input$action3)
    
    if (input$action3 > 0) {
      checkboxGroupInput(inputId = "checkGroup2",
                         label = "Choose plot(s) to generate",
                         choices = list("IPE histogams", "RE histogams","IPE compilation",
                                        "RE compilation","IPE in function of RE","FICI boxplot"))
    }
  })
  
  
  output$advice_ui <- renderText({
    req(input$action3)
    
    if (input$action3 > 0) {
      
    }
  })
  
  
  output$action4_ui <- renderUI({
    req(input$action3)
    
    if (input$action3 > 0) {
      actionButton(inputId = "action4",
                   label = "Start plotting",
                   icon = icon("play"))
    }
  })
  
  
  observeEvent(input$action4, {
    
    req(dataset_total())
    
    waiter_show(
      html = tagList(
        spin_fading_circles(),
        "Plot(s) generation..."),
      color = "#7893C2")
    on.exit(waiter_hide(), add = TRUE)
    
    if("IPE histogams" %in% input$checkGroup2 & "IPE" %in% input$checkGroup){
      min_IPE <- min(dataset_total()$IPE)
      if (min_IPE > (-20)) {
        min_IPE = 20
      } else if (min_IPE > (-40)) {
        min_IPE = 40
      } else if (min_IPE > (-60)) {
        min_IPE = 60
      } else if (min_IPE > (-80)) {
        min_IPE = 80
      } else if (min_IPE > (-100)) {
        min_IPE = 100
      }
      
      IPE_histo_input_set <- dataset_total() |> 
        dplyr::select(strain, compound_1, compound_2) |> 
        distinct()
      
      pmap(.l = IPE_histo_input_set,
           safely(.f = ~IPE_histogram_plotting_fct(data_input = dataset_total(),
                                                   strain_select = ..1,
                                                   compound1_select = ..2,
                                                   compound2_select = ..3,
                                                   IPE_min_choice = min_IPE,
                                                   filepath = paste0(file_selected_path(),"/IPE_histograms/"))
           ))}
    
    if("IPE compilation" %in% input$checkGroup2 & "IPE" %in% input$checkGroup){
      
      IPE_dataset_table <- dataset_total() |>
        mutate(comb = paste(compound_1, compound_2, sep = "/"))
      
      IPE_input_set <- IPE_dataset_table |> 
        dplyr::select(compound_1, compound_2,comb) |> 
        distinct()
      
      pmap(.l = IPE_input_set,
           safely(.f = ~IPE_compilation(data_input = IPE_dataset_table,
                                        compound1_select = ..1,
                                        compound2_select = ..2,
                                       combination_select = ..3,
                                       filepath = paste0(file_selected_path(),"/IPE_compilation/"))
           ))
      
      IPE_plot_by_comb <- IPE_compilation_comb(data_input = IPE_dataset_table,
                                               filepath = paste0(file_selected_path(),"/IPE_compilation/"))
      }
    
    if("RE histogams" %in% input$checkGroup2 & "RE" %in% input$checkGroup){
      max_RE <- max(dataset_total()$RE)
      max_RE <- ceiling(max_RE)
      
      RE_histo_input_set <- dataset_total() |> 
        dplyr::select(strain, compound_1, compound_2) |> 
        distinct()
      
      pmap(.l = RE_histo_input_set,
           safely(.f = ~RE_histogram_plotting_fct(data_input = dataset_total(),
                                                  strain_select = ..1,
                                                  compound1_select = ..2,
                                                  compound2_select = ..3,
                                                  RE_max_choice = max_RE,
                                                  filepath = paste0(file_selected_path(),"/RE_histograms/"))
           ))}
    
    if("RE compilation" %in% input$checkGroup2 & "RE" %in% input$checkGroup){
      
      RE_dataset_table <- dataset_total() |>
        mutate(comb = paste(compound_1, compound_2, sep = "/"))
      
      RE_input_set <- RE_dataset_table |> 
        dplyr::select(compound_1, compound_2,comb) |> 
        distinct()
      
      pmap(.l = RE_input_set,
           safely(.f = ~RE_compilation(data_input = RE_dataset_table,
                                       compound1_select = ..1,
                                       compound2_select = ..2,
                                       combination_select = ..3,
                                       filepath = paste0(file_selected_path(),"/RE_compilation/"))
    
           ))
      
      RE_plot_by_comb <- RE_compilation_comb(data_input = RE_dataset_table,
                                             filepath = paste0(file_selected_path(),"/RE_compilation/"))
      }
    
    
    if("FICI boxplot" %in% input$checkGroup2 & "FICI" %in% input$checkGroup){
      
      FICI_dataset_boxplot <- dataset_total() |>
        filter(plate_colors == "stair well") |> 
        mutate(comb = paste(compound_1, compound_2, sep = "/"))
      
      FICI_max_value <- ceiling(max(FICI_dataset_boxplot$FICI))
      
      boxplot_input_set <- FICI_dataset_boxplot |> 
        dplyr::select(compound_1, compound_2,comb) |> 
        distinct()
      
      pmap(.l = boxplot_input_set,
           safely(.f = ~boxplot_FICI(data_input = FICI_dataset_boxplot,
                                     compound1_select = ..1,
                                     compound2_select= ..2,
                                        combination_select = ..3,
                                        FICI_max = FICI_max_value,
                                        filepath = paste0(file_selected_path(),"/FICI_boxplot/")
           )
           ))}
    
    if("IPE in function of RE" %in% input$checkGroup2 & "IPE" %in% input$checkGroup & "RE" %in% input$checkGroup){
      min_IPE <- min(dataset_total()$IPE)
      if (min_IPE > (-20)) {
        min_IPE = 20
      } else if (min_IPE > (-40)) {
        min_IPE = 40
      } else if (min_IPE > (-60)) {
        min_IPE = 60
      } else if (min_IPE > (-80)) {
        min_IPE = 80
      } else if (min_IPE > (-100)) {
        min_IPE = 100
      }
      
      max_RE <- max(dataset_total()$RE)
      max_RE <- ceiling(max_RE)
      
      data_sim_IPE_E50 <- sim_IPE(Etotal = 50)
      data_sim_RE_E50 <- sim_RE(Etotal = 50)
      data_sim_E50 <- rbind(data_sim_IPE_E50,data_sim_RE_E50)
      
      data_sim_IPE_E60 <- sim_IPE(Etotal = 60)
      data_sim_RE_E60 <- sim_RE(Etotal = 60)
      data_sim_E60 <- rbind(data_sim_IPE_E60,data_sim_RE_E60)
      
      data_sim_IPE_E70 <- sim_IPE(Etotal = 70)
      data_sim_RE_E70 <- sim_RE(Etotal = 70)
      data_sim_E70 <- rbind(data_sim_IPE_E70,data_sim_RE_E70)
      
      data_sim_IPE_E80 <- sim_IPE(Etotal = 80)
      data_sim_RE_E80 <- sim_RE(Etotal = 80)
      data_sim_E80 <- rbind(data_sim_IPE_E80,data_sim_RE_E80)
      
      data_sim_IPE_E90 <- sim_IPE(Etotal = 90)
      data_sim_RE_E90 <- sim_RE(Etotal = 90)
      data_sim_E90 <- rbind(data_sim_IPE_E90,data_sim_RE_E90)
      
      data_sim_IPE_E100 <- sim_IPE(Etotal = 100)
      data_sim_RE_E100 <- sim_RE(Etotal = 100)
      data_sim_E100 <- rbind(data_sim_IPE_E100,data_sim_RE_E100)
      
      RE_IPE_complementarity_graph_input_set <- dataset_total() |> 
        dplyr::select(strain, compound_1, compound_2) |> 
        distinct()
      
      pmap(.l = RE_IPE_complementarity_graph_input_set,
           safely(.f = ~complementarity_RE_IPE_graph_function(data_input = dataset_total(),
                                                              strain_select = ..1,
                                                              compound1_select = ..2,
                                                              compound2_select = ..3,
                                                              IPE_min_choice = min_IPE,
                                                              RE_max_choice = max_RE,
                                                              effect_total50 = data_sim_E50,
                                                              effect_total60 = data_sim_E60,
                                                              effect_total70 = data_sim_E70,
                                                              effect_total80 = data_sim_E80,
                                                              effect_total90 = data_sim_E90,
                                                              effect_total100 = data_sim_E100,
                                                              filepath = paste0(file_selected_path(),"/IPE_RE_comparisons/"))
           ))}
    
    
  })
  
}

# Run the app ----------------------

shinyApp(ui = ui, server = server)

