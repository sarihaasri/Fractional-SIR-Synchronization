function dydt = model_new_hetero(~, y, params)
    n = params.n;
    S = y(1:n);
    I = y(n+1:2*n);
    
    beta  = params.beta(:);     
    N     = params.N(:);
    gamma = params.gamma;
    sigma = params.sigma;
    mu    = params.mu;
    A     = params.A;        
    
    infection = (beta ./ N) .* S .* I;
    
    diff_S = sigma * (A * S);
    diff_I = sigma * (A * I);
    
    dSdt = mu .* N - diff_S - infection - mu .* S;
    dIdt = -diff_I + infection - (gamma + mu) .* I;
    
    dydt = [dSdt; dIdt];
end