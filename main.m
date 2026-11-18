%valores base

N = 5; %número de andares do prédio
m = 10; %massa dos andares
c = 10; %coeficiente de amortecimento
k = 10; %coeficiente de elasticidade
x0 = zeros(N, 1); %posição inicial
v0 = zeros(N, 1); %velocidade inicial

%matrizes do enunciado

A = criaMatrizA(N); %cria a matriz A, como descrita no enunciado
M = eye(N) * m;
C = c * A;
K = k * A;

[D,V] = Espectral(N)

function A = criaMatrizA(N)
A = zeros(N, N);

for i = 1:N
    if i == N %na última linha
        A(i, i) = 1;
    else
        A(i, i) = 2; %nas de mais linhas
    end

    if i > 1 %garante que não terá out of bounds
        A(i, i-1) = -1;
    end
    if i < N %garante que não terá out of bounds
        A(i, i+1) = -1;
    end
end
end

function [D,V] = Espectral(N)
% Retorna a decomposição despectral da
% matriz A= [[2,-1,...],[-1,2-1,...]...]
% Entradas:
% - N: tamanho da matriz
% Sa´ıdas:
% - matrizes D e V, tais que A=VDV^T

V = ones(N, N); % matriz com os vetores v em coluna
autoValores = calculoAutoValores(N);

for v = 1:N
    % V(2, v) = -(2 - autoValores(1)); % assim é como está no documento
    V(2, v) = (2 - autoValores(v)); % assim é como o gemini afirma ser certo
    norma = 1 + (V(2, v))^2; % já levando em conta o 1 da primeira linha;
    for i = 3:N
        % V(i, v) = (2 - autoValores(i-1))*V(i-1, v) - V(i-2, v); % assim como está no documento
        V(i, v) = (2 - autoValores(v))*V(i-1, v) - V(i-2, v); % assim é como o gemini afirma estar certo
        norma = norma + (V(i, v))^2;
    end
    for i = 1:N
        V(i, v) = V(i, v) / sqrt(norma);
    end
end


D = zeros(N, N);

for i = 1:N
    D(i, i) = autoValores(i);
end

end

function vecS = calculoAutoValores(N)

vecS = ones(1, N);

for k = 1:N
    rad = ((2*k - 1)*pi)/(2*(2*N + 1));
    vecS(k) = 4 * (sin(rad))^2;
end

end