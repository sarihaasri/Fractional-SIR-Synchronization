function dydt = model_new(~, y, params)
    n = params.n;
    S = y(1:n);
    I = y(n+1:2*n);

    beta  = params.beta;
    gamma = params.gamma;
    sigma   = params.sigma;
    mu    = params.mu;
    N     = params.N;
    A     = params.A; 

    infection = (beta ./ N) .* S .* I;

    dSdt = mu * N - sigma * (A * S) - infection - mu * S;
    dIdt = -sigma * (A * I) + infection - (gamma + mu) * I;

    dydt = [dSdt; dIdt];
end