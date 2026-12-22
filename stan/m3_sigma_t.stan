// Modelo 3 (Com hierarquia e um desvio padrao para cada tempo)
// - Igual ao m3_hierarquico.stan, mas o sigma_delta unico vira um vetor:
//   sigma_delta[t] e a variacao do efeito da IA entre as pessoas no tempo t
// - Parametros de item (a_fixo, b_fixo) entram fixos (estimados pelo mirt)
// - Sem phi: cada usuario de IA tem um efeito proprio em cada tempo t >= 1
// - d_hm_ia[k, t] ~ N(mu_delta[t], sigma_delta[t]) via parametrizacao nao-centrada
//   (d_hm_ia[k, t] = mu_delta[t] + sigma_delta[t] * z_delta[k, t]), como no hierarquico
// - Cada sigma_delta[t] recebe a mesma half-normal(0, 1) do sigma unico, independentes:
//   a prior marginal de cada efeito nao muda, so deixa de haver um sigma comum aos tempos
// - Suporta T >= 2 tempos (ex.: T = 3 ou T = 4):
//     t = 0:    theta_{i0}
//     t >= 1:   theta_{it} = theta_{i0} + I_i * d_hm_{i,t} + t * d_h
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
  vector[T - 1] mu_delta;                         // efeito medio da IA na populacao, por tempo
  vector<lower=0>[T - 1] sigma_delta;             // variacao do efeito entre pessoas, por tempo
  matrix[N_ia, T - 1] z_delta;                    // componente padronizada (nao-centrada)
  real d_h;                                       // efeito humano por tempo
}
transformed parameters {
  // Coluna t: mu_delta[t] + sigma_delta[t] * z_delta[, t]
  matrix[N_ia, T - 1] d_hm_ia = rep_matrix(mu_delta', N_ia)
                                + diag_post_multiply(z_delta, sigma_delta);

  matrix[N, T] theta;
  theta[, 1] = theta0;
  for (t in 2:T) {
    vector[N] col_t = theta0 + (t - 1) * d_h;
    col_t[idx_ia] = col_t[idx_ia] + d_hm_ia[, t - 1];
    theta[, t] = col_t;
  }
}
model {
  theta0             ~ std_normal();
  mu_delta           ~ std_normal();              // N(0, 1)
  sigma_delta        ~ std_normal();              // half-normal(0, 1) em cada tempo
  to_vector(z_delta) ~ std_normal();              // implica d_hm_ia[, t] ~ N(mu_delta[t], sigma_delta[t])
  d_h                ~ std_normal();

  matrix[T * N, 1] theta_col = to_matrix(to_vector(theta));
  target += reduce_sum(soma_parcial, Y, grainsize, theta_col, alpha_item, a_fixo);
}
generated quantities {
  // Efeito medio da IA entre os usuarios da amostra em cada tempo
  vector[T - 1] media_delta;
  for (t in 1:(T - 1)) {
    media_delta[t] = mean(d_hm_ia[, t]);
  }
}
