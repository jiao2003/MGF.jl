const CANDIDATES = (
    (name="Poisson", parameters=1, mgf=poisson_mgf, start=poisson_start, probabilities=poisson_probabilities),
    (name="NB", parameters=2, mgf=negative_binomial_mgf, start=negative_binomial_start, probabilities=negative_binomial_probabilities),
    (name="Telegraph", parameters=3, mgf=telegraph_mgf, start=telegraph_start, probabilities=telegraph_probabilities)
)

