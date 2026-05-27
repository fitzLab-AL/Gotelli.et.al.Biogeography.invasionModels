# ==============================================================================
# tss.R
#
# Purpose : Function to calculate the True Skill Statistic (TSS), used to
#           validate predicted population growth against observed occurrence
#           in 03_cheatgrass.R.
# Project : See README.md and the associated manuscript.
# Authors : See README.md.
# Contact : Matthew C. Fitzpatrick <mfitzpatrick@umces.edu>
# License : MIT (see LICENSE)
# Usage   : source("functions/tss.R")
# ==============================================================================
#
# FUNCTION calculate_tss
#
# Arguments:
#   - obs : a vector of observed values (0 or 1)
#   - pred: a vector of predicted values (0 or 1)
#
# Returns:
#   - the True Skill Statistic (TSS)
#
# The TSS is calculated as:
#   TSS = Sensitivity + Specificity - 1
# Where:
#   - Sensitivity = TP / (TP + FN)
#   - Specificity = TN / (TN + FP)
#   TP = True Positives  (correctly predicted 1s)
#   TN = True Negatives  (correctly predicted 0s)
#   FP = False Positives (incorrectly predicted 1s)
#   FN = False Negatives (incorrectly predicted 0s)
# ------------------------------------------------------------------------------
calculate_tss <- function(obs, pred) {
  # Create a confusion matrix
  confusion_matrix <- table(observed = obs, predicted = pred)

  # Extract the values from the confusion matrix
  # The row and column names are '0' and '1'
  tn <- confusion_matrix[1, 1]
  fp <- confusion_matrix[1, 2]
  fn <- confusion_matrix[2, 1]
  tp <- confusion_matrix[2, 2]

  # Calculate sensitivity (true positive rate)
  sensitivity <- tp / (tp + fn)

  # Calculate specificity (true negative rate)
  specificity <- tn / (tn + fp)

  # Calculate TSS
  tss <- sensitivity + specificity - 1

  return(tss)
}
# ------------------------------------------------------------------------------
