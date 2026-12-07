#' @title Gowanlock-inspired catalog habitability (experimental)
#'
#' @description
#' Reduced Galactic habitability screening based on a user-supplied
#' planet catalog and sterilization events; static Cartesian positions,
#' deterministic sterilization radii and a required uninterrupted
#' evolution interval. Does not reproduce the original synthetic Galaxy,
#' metallicity model or supernova luminosity distributions.
#'
#' @param planets Data frame with x, y, z, formation_time,
#'   and eligible (logical).
#' @param events Data frame with x, y, z, time, and radius;
#'   may have zero rows.
#' @param now Evaluation time, using the same time units as catalogs.
#' @param evolution_time Required uninterrupted time for complex life.
#'   Spatial coordinates and radii must share units.
#'
#' @details
#' An event resets a planet when their Euclidean separation is no
#' greater than the event radius and the event occurs between planet
#' formation and the evaluation time.
#'
#' A planet is classified as habitable if eligible and the time since
#' its latest reset is at least evolution_time.
#'
#' Coordinates and event radii must use a common length unit;
#' all times must share a time unit and origin.
#'
#' The fraction uses all supplied planets as the denominator.
#' This experimental screening model is not the original
#' synthetic-Galaxy simulation.
#'
#' @section Historical Background:
#' Gowanlock, Patton and McConnell (2011) constructed a Galactic
#' habitability model that explicitly generated individual stars
#' and incorporated planetary eligibility and sterilization by
#' Type Ia and Type II supernovae.
#'
#' Their work advanced spatially resolved analyses of the Galactic
#' habitable zone by considering the competition between environments
#' conducive to planet formation and destructive astrophysical events.
#'
#' The current function isolates the spatial and temporal
#' sterilization-screening concept and accepts externally prepared
#' catalogs; it is not the published population synthesis.
#'
#' @section Assumptions:
#' Planets and sterilizing events are represented by fixed Cartesian
#' coordinates in a common spatial unit.
#'
#' A planet has a specified formation time and an externally assigned
#' binary eligibility criterion.
#'
#' An event causes a complete reset if its distance is no greater
#' than its assigned radius and its time is between formation
#' and evaluation.
#'
#' Potential habitability for complex life is defined by the presence
#' of an eligible planet and a sufficiently long uninterrupted
#' interval since formation or the most recent reset.
#'
#' Events do not otherwise change the planet or its subsequent
#' evolution.
#'
#' @section Limitations:
#' The original Galaxy structure, star formation and metallicity
#' prescriptions, stellar evolution and supernova progenitor and
#' luminosity models are not reproduced.
#'
#' Static positions neglect orbital motion and migration.
#' Spherical deterministic sterilization zones omit radiation
#' transport, shielding, partial biological survival and uncertainty
#' in event severity.
#'
#' The fixed evolution interval is a scenario assumption, not an
#' established universal timescale.
#'
#' The fraction applies only to the supplied planet catalog,
#' not to all Galactic stars.
#'
#' A habitability classification is not evidence of actual
#' complex life.
#'
#' @section Computational Details:
#' The function validates required data-frame columns, finite
#' coordinates, nonnegative times and radii, logical nonmissing
#' eligibility, and formation times not exceeding now.
#'
#' Empty event catalogs are allowed.
#'
#' Each event is compared with all planets using Euclidean distance;
#' events in the future are skipped.
#'
#' The latest applicable event time is retained through a maximum
#' operation, so chronological sorting is not necessary.
#'
#' Uninterrupted time is now minus last_reset; comparison with
#' evolution_time yields a logical classification.
#'
#' Runtime is proportional to the product of catalog sizes.
#' No spatial indexing, stochastic sampling or numerical calibration
#' is performed.
#'
#' @return
#' A list containing per-planet screening results, the number
#' of planets classified as habitable, and the corresponding fraction.
#'
#' @examples
#' \dontrun{
#' planets <- data.frame(
#'   x = 0,
#'   y = 0,
#'   z = 0,
#'   formation_time = 0,
#'   eligible = TRUE
#' )
#'
#' events <- data.frame(
#'   x = numeric(),
#'   y = numeric(),
#'   z = numeric(),
#'   time = numeric(),
#'   radius = numeric()
#' )
#'
#' gowanlock(
#'   planets = planets,
#'   events = events,
#'   now = 10,
#'   evolution_time = 4
#' )
#' }
#'
#' @references
#' Gowanlock, M. G., Patton, D. R., and McConnell, S. M. (2011).
#' A model of habitability within the Milky Way galaxy.
#' \emph{Astrobiology}.
#' \doi{10.1089/ast.2010.0555}
#'
#' @keywords internal

gowanlock <- function(planets, events, now, evolution_time) {

  pc <- c("x", "y", "z", "formation_time", "eligible")
  ec <- c("x", "y", "z", "time", "radius")

  if (
    !is.data.frame(planets) ||
    !all(pc %in% names(planets)) ||
    nrow(planets) == 0L ||
    !is.data.frame(events) ||
    !all(ec %in% names(events))
  ) {
    stop("Invalid catalogs", call. = FALSE)
  }

  .et_num(now, "now", scalar = TRUE)

  .et_num(
    evolution_time,
    "evolution_time",
    scalar = TRUE
  )

  for (nm in c("x", "y", "z")) {

    .et_num(planets[[nm]], nm, lower = -Inf)

    if (nrow(events)) {
      .et_num(events[[nm]], nm, lower = -Inf)
    }
  }

  .et_num(
    planets$formation_time,
    "formation_time",
    upper = now
  )

  if (
    !is.logical(planets$eligible) ||
    anyNA(planets$eligible)
  ) {
    stop("eligible must be logical", call. = FALSE)
  }

  if (nrow(events)) {
    .et_num(events$time, "event time")
    .et_num(events$radius, "radius")
  }

  last <- planets$formation_time

  for (i in seq_len(nrow(events))) {

    if (events$time[i] > now) {
      next
    }

    distance <- sqrt(
      (planets$x - events$x[i])^2 +
        (planets$y - events$y[i])^2 +
        (planets$z - events$z[i])^2
    )

    hit <- distance <= events$radius[i] &
      events$time[i] >= planets$formation_time

    last[hit] <- pmax(
      last[hit],
      events$time[i]
    )
  }

  planets$last_reset <- last

  planets$uninterrupted_time <- now - last

  planets$habitable <- planets$eligible &
    planets$uninterrupted_time >= evolution_time

  list(
    planets = planets,
    n_habitable = sum(planets$habitable),
    fraction = mean(planets$habitable)
  )
}
