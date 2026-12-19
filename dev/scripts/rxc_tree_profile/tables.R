## Fixed table set for profiling tree-rxc.
mp <- list(
  mp1 = matrix(c(1,1,1,0,0,0,1,3,3, 4,4,4,4,4,4,4,1,1),
               nrow = 2, byrow = TRUE),
  mp2 = matrix(c(2,0,1,2,6, 1,3,1,1,1, 1,0,3,1,0, 1,2,1,2,0),
               nrow = 4, byrow = TRUE),
  mp3 = matrix(c(2,0,1,2,6,5, 1,3,1,1,1,2, 1,0,3,1,0,0,
                 1,2,1,2,0,0), nrow = 4, byrow = TRUE),
  mp4 = matrix(c(1,1,1,0,0,0,1,2,4, 4,4,4,5,5,5,6,5,0,
                 1,1,1,0,0,0,1,2,4), nrow = 3, byrow = TRUE),
  mp5 = matrix(c(1,2,2,1,1,0, 2,0,0,2,3,0, 0,1,1,1,2,7,
                 1,1,2,0,0,0, 0,1,1,1,1,0), nrow = 5, byrow = TRUE)
)
storage.mode(mp$mp1) <- 'integer'
mp <- lapply(mp, function(x) { storage.mode(x) <- 'integer'; x })

rand_rxc <- function(m, c, n) {
  r <- as.integer(rmultinom(1, n, rep(1, m)))
  cc <- as.integer(rmultinom(1, n, rep(1, c)))
  r2dtable(1, r, cc)[[1]]
}
set.seed(20261122)
rnd <- list(
  r4x4n40 = rand_rxc(4, 4, 40), r4x4n60 = rand_rxc(4, 4, 60),
  r3x5n50 = rand_rxc(3, 5, 50), r5x3n50 = rand_rxc(5, 3, 50),
  r4x5n36 = rand_rxc(4, 5, 36), r5x4n36 = rand_rxc(5, 4, 36),
  r3x4n90 = rand_rxc(3, 4, 90), r3x3n150 = rand_rxc(3, 3, 150))
