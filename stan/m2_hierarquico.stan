// Modelo 2 (Com hierarquia - estima media global mu_delta e desvio sigma_delta)
// - Parametros de item (a_fixo, b_fixo) entram fixos (estimados pelo mirt)
// - d_hm_ia ~ N(mu_delta, sigma_delta) via parametrizacao nao-centrada
//   (d_hm_ia = mu_delta + sigma_delta * z_delta) para evitar funil de Neal com N=50
// - d_hm_ia e phi_ia estimados apenas para os N_ia usuarios de IA
// - Suporta T >= 2 tempos (ex.: T = 3 ou T = 4):
//     t = 0:    theta_{i0}
//     t >= 1:   theta_{it} = theta_{i0} + I_i * d_hm_i * phi_i^(t-1) + t * d_h
functions {
  real soma_parcial(array[,] int Yfatia, int start, int end,
                    matrix theta_col, vector alpha_item, vector a_fixo) {
    real lp = 0;
    for (k in 1:(end - start + 1)) {
      int j = start + k - 1;
      lp += bernoulli_logit_glm_lpmf(
        Yfatia[k] | theta_col, alpha_item[j], rep_vector(a_fixo[j], 1)
      );
    }
    return lp;
  }
}
data {
  int<lower=1> N;                                 // individuos
  int<lower=1> J;                                 // itens
  int<lower=2> T;                                 // instantes de tempo (3 ou 4)
  array[T, N, J] int<lower=0, upper=1> X;         // respostas 0/1
  int<lower=1> N_ia;                              // quantidade de usuarios de IA
  array[N_ia] int<lower=1, upper=N> idx_ia;       // indices dos usuarios de IA
  vector<lower=0>[J] a_fixo;                      // discriminacao fixa (mirt)
  vector[J] b_fixo;                               // dificuldade fixa (mirt)
  real<lower=0> phi_alpha;                        // hiperparametro alpha da Beta
  real<lower=0> phi_beta;                         // hiperparametro beta da Beta
}
transformed data {
  array[J, T * N] int Y;
  vector[J] alpha_item = -a_fixo .* b_fixo;
  int grainsize = max(1, J %/% 4);
  for (j in 1:J) {
    for (t in 1:T) {
      Y[j, ((t - 1) * N + 1):(t * N)] = X[t, :, j];
    }
  }
}
parameters {
  vector[N] theta0;
  real mu_delta;                                  // media populacional de delta_i^{hm}
  real<lower=0> sigma_delta;                      // desvio padrao populacional
  vector[N_ia] z_delta;                           // componente padronizada (nao-centrada)
  real d_h;                                       // efeito humano por tempo
  vector<lower=0, upper=1>[N_ia] phi_ia;          // retencao (so usuarios de IA)
}
transformed parameters {
  vector[N_ia] d_hm_ia = mu_delta + sigma_delta * z_delta;

  matrix[N, T] theta;
  theta[, 1] = theta0;
  {
    vector[N_ia] phi_pow = rep_vector(1.0, N_ia);
    for (t in 2:T) {
      vector[N] col_t = theta0 + (t - 1) * d_h;
      if (t > 2) {
        phi_pow = phi_pow .* phi_ia;
      }
      col_t[idx_ia] = col_t[idx_ia] + (d_hm_ia .* phi_pow);
      theta[, t] = col_t;
    }
  }
}
model {
  theta0      ~ std_normal();
  mu_delta    ~ std_normal();                     // N(0, 1)
  sigma_delta ~ std_normal();                     // half-normal(0, 1)
  z_delta     ~ std_normal();                     // implica d_hm_ia ~ N(mu_delta, sigma_delta)
  d_h         ~ std_normal();
  phi_ia      ~ beta(phi_alpha, phi_beta);

  matrix[T * N, 1] theta_col = to_matrix(to_vector(theta));
  target += reduce_sum(soma_parcial, Y, grainsize, theta_col, alpha_item, a_fixo);
}
