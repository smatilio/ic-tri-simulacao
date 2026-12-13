// Modelo 3 (Sem hierarquia - efeito da IA livre por pessoa e por tempo)
// - Parametros de item (a_fixo, b_fixo) entram fixos (estimados pelo mirt)
// - Sem phi: cada usuario de IA tem um efeito proprio em cada tempo t >= 1,
//   de qualquer sinal (permite os padroes + -, + + e - - entre os tempos)
// - Prior sem hierarquia: d_hm_ia[k, t] ~ N(0, 1), independentes
// - Suporta T >= 2 tempos (ex.: T = 3 ou T = 4):
//     t = 0:    theta_{i0}
//     t >= 1:   theta_{it} = theta_{i0} + I_i * d_hm_{i,t} + t * d_h
// - Verossimilhanca igual a dos Modelos 1 e 2 (bernoulli_logit_glm + reduce_sum)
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
  matrix[N_ia, T - 1] d_hm_ia;                    // efeito da IA: linha = usuario, coluna = tempo t
  real d_h;                                       // efeito humano por tempo
}
transformed parameters {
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
  to_vector(d_hm_ia) ~ std_normal();              // sem hierarquia: N(0, 1)
  d_h                ~ std_normal();

  matrix[T * N, 1] theta_col = to_matrix(to_vector(theta));
  target += reduce_sum(soma_parcial, Y, grainsize, theta_col, alpha_item, a_fixo);
}
generated quantities {
  // Efeito medio da IA entre os usuarios em cada tempo (comparavel com mu no hierarquico)
  vector[T - 1] media_delta;
  for (t in 1:(T - 1)) {
    media_delta[t] = mean(d_hm_ia[, t]);
  }
}
