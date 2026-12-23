suppressPackageStartupMessages({library(grid)})
.ic <- function(..., col, lwd=0.8, fill=NA) {
  args <- list(...)
  gpar(col=col, fill=fill, lwd=lwd, lineend="round", linejoin="round")
}
person_g <- function(col, fill=NA) {
  gTree(children=gList(
    circleGrob(x=.5, y=.74, r=.15, gp=gpar(col=col, fill=fill, lwd=0.8)),
    xsplineGrob(x=c(.18,.5,.82,.5,.18), y=c(.12,.10,.12,.48,.12), shape=-0.6, open=FALSE,
                gp=gpar(col=col, fill=fill, lwd=0.8))))
}
tube_g <- function(col, fill=NA) {
  gTree(children=gList(
    roundrectGrob(x=.5, y=.5, width=.30, height=.76, r=unit(.12,"npc"), gp=gpar(col=col, fill=NA, lwd=0.8)),
    polylineGrob(x=c(.35,.50,.65), y=c(.10,.10,.10), gp=gpar(col=col, lwd=0.8)),
    rectGrob(x=.5, y=.93, width=.40, height=.12, gp=gpar(col=col, fill=NA, lwd=0.8)),
    linesGrob(x=c(.37,.63), y=c(.34,.34), gp=gpar(col=col, lwd=0.8)),
    linesGrob(x=c(.40,.60), y=c(.24,.24), gp=gpar(col=col, lwd=0.6))))
}
drop_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.5,.20,.34,.5,.66,.80,.5), y=c(.94,.42,.18,.08,.18,.42,.94), shape=-0.5, open=FALSE,
                gp=gpar(col=col, fill=fill, lwd=0.8)),
    circleGrob(x=.42, y=.40, r=.055, gp=gpar(col=col, fill=NA, lwd=0.6))))
}
protein_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.18,.30,.44,.36,.24,.36,.52,.66,.82), y=c(.28,.62,.78,.50,.30,.48,.70,.54,.30),
                shape=-0.7, open=FALSE, gp=gpar(col=col, fill=NA, lwd=1.1)),
    xsplineGrob(x=c(.22,.42,.58,.74,.80), y=c(.20,.32,.18,.30,.16), shape=-0.8, open=TRUE, gp=gpar(col=col, lwd=0.8))))
}
chromosome_g <- function(col, fill=NA) {
  gTree(children=gList(
    polygonGrob(x=c(.34,.66,.62,.55,.62,.66,.34,.38,.45,.38), y=c(.94,.94,.68,.60,.52,.06,.06,.52,.60,.68),
                gp=gpar(col=col, fill=fill, lwd=0.8)),
    linesGrob(x=c(.44,.56), y=c(.72,.72), gp=gpar(col=col, lwd=0.6)),
    linesGrob(x=c(.44,.56), y=c(.48,.48), gp=gpar(col=col, lwd=0.6))))
}
funnel_g <- function(col, fill=NA) {
  gTree(children=gList(polygonGrob(
    x=c(.14,.86,.86,.60,.60,.40,.40,.14), y=c(.90,.90,.72,.48,.12,.12,.48,.72),
    gp=gpar(col=col, fill=fill, lwd=0.8))))
}
coloc_g <- function(col, fill=NA) {
  gTree(children=gList(
    circleGrob(x=.38, y=.5, r=.27, gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.62, y=.5, r=.27, gp=gpar(col=col, fill=NA, lwd=0.8)),
    polygonGrob(x=c(.5,.58,.66,.72,.72,.66,.58,.5,.42,.36,.30,.30,.36,.42),
                y=c(.66,.62,.58,.5,.5,.42,.38,.34,.38,.42,.5,.5,.58,.62),
                gp=gpar(col=NA, fill=col, alpha=.25))))
}
window_g <- function(col, fill=NA) {
  gTree(children=gList(
    circleGrob(x=.44, y=.56, r=.30, gp=gpar(col=col, fill=NA, lwd=1.0)),
    linesGrob(x=c(.66,.88), y=c(.34,.12), gp=gpar(col=col, lwd=1.4)),
    linesGrob(x=c(.30,.58), y=c(.66,.66), gp=gpar(col=col, lwd=0.6)),
    linesGrob(x=c(.30,.30), y=c(.48,.56), gp=gpar(col=col, lwd=0.6)),
    linesGrob(x=c(.30,.34), y=c(.50,.50), gp=gpar(col=col, lwd=0.6)),
    linesGrob(x=c(.38,.42), y=c(.50,.50), gp=gpar(col=col, lwd=0.6))))
}
pituitary_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.16,.28,.44,.56,.66,.74,.84), y=c(.26,.34,.36,.38,.42,.52,.62), shape=-0.7, open=TRUE, gp=gpar(col=col, lwd=0.8)),
    xsplineGrob(x=c(.70,.78,.84,.78,.70), y=c(.64,.72,.62,.50,.46), shape=-0.6, open=FALSE, gp=gpar(col=col, fill=fill, lwd=0.8)),
    xsplineGrob(x=c(.12,.26,.48,.68), y=c(.14,.12,.12,.20), shape=-0.6, open=TRUE, gp=gpar(col=col, lwd=0.7))))
}
pancreas_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.12,.24,.32,.46,.58,.72,.84,.88,.80,.64,.52,.40,.28,.18,.12),
                y=c(.48,.62,.66,.60,.56,.60,.50,.38,.30,.26,.34,.42,.38,.36,.48), shape=-0.7, open=FALSE,
                gp=gpar(col=col, fill=fill, lwd=0.8)),
    linesGrob(x=c(.28,.40,.52,.64,.74), y=c(.48,.46,.44,.46,.46), gp=gpar(col=col, lwd=0.6)),
    circleGrob(x=.36, y=.54, r=.025, gp=gpar(col=col, fill=col)), circleGrob(x=.52, y=.50, r=.025, gp=gpar(col=col, fill=col)),
    circleGrob(x=.68, y=.48, r=.025, gp=gpar(col=col, fill=col))))
}
parathyroid_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.50,.36,.22,.18,.26,.40,.50,.60,.74,.82,.78,.64,.50),
                y=c(.64,.72,.76,.62,.46,.40,.50,.40,.46,.62,.76,.72,.64), shape=-0.4, open=FALSE,
                gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.32, y=.62, r=.055, gp=gpar(col=col, fill=fill, lwd=0.8)),
    circleGrob(x=.68, y=.62, r=.055, gp=gpar(col=col, fill=fill, lwd=0.8)),
    circleGrob(x=.40, y=.36, r=.055, gp=gpar(col=col, fill=fill, lwd=0.8)),
    circleGrob(x=.60, y=.36, r=.055, gp=gpar(col=col, fill=fill, lwd=0.8))))
}
bone_g <- function(col, fill=NA) {
  gTree(children=gList(
    polygonGrob(x=c(.34,.30,.22,.26,.34,.40,.60,.66,.74,.70,.66,.60,.40),
                y=c(.92,.84,.80,.72,.70,.64,.12,.08,.14,.24,.36,.16,.80),
                gp=gpar(col=col, fill=NA, lwd=0.8))))
}
balance_g <- function(col, fill=NA) {
  gTree(children=gList(
    linesGrob(x=c(.5,.5), y=c(.12,.82), gp=gpar(col=col, lwd=0.8)),
    linesGrob(x=c(.16,.84), y=c(.76,.76), gp=gpar(col=col, lwd=0.8)),
    polygonGrob(x=c(.10,.28,.18), y=c(.56,.56,.68), gp=gpar(col=col, fill=NA, lwd=0.7)),
    polygonGrob(x=c(.72,.90,.80), y=c(.56,.56,.68), gp=gpar(col=col, fill=NA, lwd=0.7)),
    linesGrob(x=c(.34,.66), y=c(.12,.12), gp=gpar(col=col, lwd=0.8))))
}
scissors_g <- function(col, fill=NA) {
  gTree(children=gList(
    circleGrob(x=.28, y=.26, r=.11, gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.28, y=.74, r=.11, gp=gpar(col=col, fill=NA, lwd=0.8)),
    linesGrob(x=c(.36,.86), y=c(.36,.80), gp=gpar(col=col, lwd=0.8)),
    linesGrob(x=c(.36,.86), y=c(.64,.20), gp=gpar(col=col, lwd=0.8))))
}
target_g <- function(col, fill=NA) {
  gTree(children=gList(
    circleGrob(x=.5, y=.5, r=.36, gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.5, y=.5, r=.22, gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.5, y=.5, r=.07, gp=gpar(col=col, fill=fill, lwd=0.8)),
    linesGrob(x=c(.06,.22), y=c(.5,.5), gp=gpar(col=col, lwd=0.7)),
    linesGrob(x=c(.78,.94), y=c(.5,.5), gp=gpar(col=col, lwd=0.7)),
    linesGrob(x=c(.5,.5), y=c(.06,.22), gp=gpar(col=col, lwd=0.7)),
    linesGrob(x=c(.5,.5), y=c(.78,.94), gp=gpar(col=col, lwd=0.7))))
}
heart_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.5,.76,.88,.80,.64,.5,.36,.20,.12,.24,.5),
                y=c(.88,.86,.72,.52,.36,.14,.36,.52,.72,.86,.88), shape=-0.55, open=FALSE,
                gp=gpar(col=col, fill=fill, lwd=0.8)),
    polylineGrob(x=c(.32,.46,.56,.70), y=c(.72,.60,.40,.34), gp=gpar(col=col, lwd=0.6))))
}
brain_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.50,.28,.14,.10,.20,.18,.30,.34,.46,.50,.54,.66,.70,.82,.80,.90,.86,.72,.50),
                y=c(.90,.88,.80,.70,.62,.50,.42,.30,.22,.12,.22,.30,.42,.50,.62,.70,.80,.88,.90), shape=-0.6, open=FALSE,
                gp=gpar(col=col, fill=NA, lwd=0.8)),
    linesGrob(x=c(.50,.50), y=c(.14,.86), gp=gpar(col=col, lwd=0.6)),
    polylineGrob(x=c(.26,.34,.28,.38), y=c(.70,.60,.50,.42), gp=gpar(col=col, lwd=0.6)),
    polylineGrob(x=c(.74,.66,.72,.62), y=c(.70,.60,.50,.42), gp=gpar(col=col, lwd=0.6))))
}
gut_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.22,.38,.46,.38,.56,.72,.64,.46,.34,.46,.64,.76),
                y=c(.80,.78,.68,.56,.52,.46,.32,.28,.44,.58,.62,.78), shape=-0.8, open=TRUE, gp=gpar(col=col, lwd=0.8)),
    linesGrob(x=c(.22,.22), y=c(.80,.92), gp=gpar(col=col, lwd=0.8))))
}
kidney_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.50,.26,.14,.18,.34,.46,.34,.20,.28,.50), y=c(.88,.86,.70,.46,.28,.10,.22,.38,.60,.50),
                shape=-0.55, open=FALSE, gp=gpar(col=col, fill=NA, lwd=0.8)),
    polylineGrob(x=c(.46,.56,.62), y=c(.34,.22,.06), gp=gpar(col=col, lwd=0.7))))
}
skin_g <- function(col, fill=NA) {
  gTree(children=gList(
    polylineGrob(x=c(.12,.26,.40,.54,.68,.82), y=c(.30,.36,.30,.36,.30,.36), gp=gpar(col=col, lwd=0.8)),
    polylineGrob(x=c(.12,.26,.40,.54,.68,.82), y=c(.50,.56,.50,.56,.50,.56), gp=gpar(col=col, lwd=0.8)),
    polylineGrob(x=c(.12,.26,.40,.54,.68,.82), y=c(.70,.76,.70,.76,.70,.76), gp=gpar(col=col, lwd=0.8)),
    linesGrob(x=c(.22,.22), y=c(.22,.16), gp=gpar(col=col, lwd=0.7)),
    linesGrob(x=c(.60,.60), y=c(.22,.16), gp=gpar(col=col, lwd=0.7))))
}
blood_g <- function(col, fill=NA) {
  gTree(children=gList(
    circleGrob(x=.38, y=.56, r=.24, gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.68, y=.38, r=.18, gp=gpar(col=col, fill=NA, lwd=0.8)),
    linesGrob(x=c(.26,.50), y=c(.56,.56), gp=gpar(col=col, lwd=0.6)),
    linesGrob(x=c(.38,.38), y=c(.44,.68), gp=gpar(col=col, lwd=0.6))))
}
muscle_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.14,.40,.58,.72,.86,.72,.58,.40,.14), y=c(.30,.10,.08,.18,.34,.60,.70,.72,.60),
                shape=-0.7, open=FALSE, gp=gpar(col=col, fill=NA, lwd=0.8)),
    linesGrob(x=c(.20,.80), y=c(.42,.50), gp=gpar(col=col, lwd=0.6))))
}
repro_g <- function(col, fill=NA) {
  gTree(children=gList(
    circleGrob(x=.38, y=.58, r=.20, gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.66, y=.40, r=.20, gp=gpar(col=col, fill=NA, lwd=0.8)),
    circleGrob(x=.38, y=.58, r=.05, gp=gpar(col=col, fill=col)),
    circleGrob(x=.66, y=.40, r=.05, gp=gpar(col=col, fill=col))))
}
lung_g <- function(col, fill=NA) {
  gTree(children=gList(
    linesGrob(x=c(.5,.5), y=c(.90,.62), gp=gpar(col=col, lwd=0.8)),
    xsplineGrob(x=c(.5,.34,.16,.16,.30,.46,.5), y=c(.64,.64,.52,.34,.26,.36,.46), shape=-0.5, open=FALSE, gp=gpar(col=col, fill=NA, lwd=0.8)),
    xsplineGrob(x=c(.5,.66,.84,.84,.70,.54,.5), y=c(.64,.64,.52,.34,.26,.36,.46), shape=-0.5, open=FALSE, gp=gpar(col=col, fill=NA, lwd=0.8))))
}
liver_g <- function(col, fill=NA) {
  gTree(children=gList(
    xsplineGrob(x=c(.12,.30,.52,.78,.90,.78,.52,.28,.12), y=c(.66,.80,.76,.66,.48,.30,.24,.30,.42),
                shape=-0.55, open=FALSE, gp=gpar(col=col, fill=NA, lwd=0.8)),
    polylineGrob(x=c(.34,.50,.58), y=c(.62,.46,.30), gp=gpar(col=col, lwd=0.6))))
}
nerve_g <- function(col, fill=NA) {
  gTree(children=gList(
    linesGrob(x=c(.5,.5), y=c(.06,.82), gp=gpar(col=col, lwd=0.8)),
    polylineGrob(x=c(.5,.30,.18), y=c(.66,.80,.86), gp=gpar(col=col, lwd=0.7)),
    polylineGrob(x=c(.5,.72,.84), y=c(.54,.68,.74), gp=gpar(col=col, lwd=0.7)),
    polylineGrob(x=c(.5,.32,.22), y=c(.34,.22,.16), gp=gpar(col=col, lwd=0.7)),
    polylineGrob(x=c(.5,.70,.80), y=c(.42,.30,.24), gp=gpar(col=col, lwd=0.7)),
    circleGrob(x=.5, y=.84, r=.07, gp=gpar(col=col, fill=NA, lwd=0.7))))

}
