%alunos da entrega:

%Gustavo Coutinho Emilião Pinto 17864621
%Júlia Arakaki Yoshimatsu 17901326
%Pedro Paulo Lima Soares 16897028

%valores base

N = 5; %número de andares do prédio
m = 10; %massa dos andares
c = 10; %coeficiente de amortecimento
k = 10; %coeficiente de elasticidade
x0 = zeros(N, 1); %posição inicial
v0 = zeros(N, 1); %velocidade inicial

dt = 0.1; %delta t entre cada instante a ser considerado
t_final = 1; %instante fim da simulação
tt = 0:dt:t_final; %vetor construído a partir de ambas informações a cima

a1 = 1;
a2 = 2;
omf = 3;

%matrizes do enunciado

A = criaMatrizA(N); %cria a matriz A, como descrita no enunciado
M = eye(N) * m;
C = c * A;
K = k * A;
b = diag(M);

[D,V] = Espectral(N);

<<<<<<< HEAD
xex = SolExata(x0,v0,a1,a2,omf,b,V,D,m,c,k,tt);

funcEuler([x0; v0],tt,a1,a2,omf,diag(M),V,D,m,c,k)
=======
solExata = SolExata(x0,v0,a1,a2,omf,b,V,D,m,c,k,tt)
%solEuler = funcEuler([x0; v0],tt,a1,a2,omf,diag(M),V,D,m,c,k)
%solRK4 = funcRK4([x0; v0],tt,a1,a2,omf,diag(M),V,D,m,c,k)
>>>>>>> 90e28d75e6d2dda91633080883f1ec821fa4a592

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



function xex = SolExata(x0,v0,a1,a2,omf,b,V,D,m,c,k,tt)
    % Retorna a solucao "exata" do problema no vetor de tempo tt
    % Entradas:
    % - x0,v0 : condicoes iniciais (vetores de pos. e vel.)
    % - omf: frequencia de forcagen externa, devida ao terremoto
    % - a1,a2 : amplitude do termo de forca externa, na forma a1.cos(omf*tt) + a2.sin(omf*tt)
    % - b: vetor de forcante
    % - V,D: decomposicao de autovalores.vetores de A
    % - m,c,k : massa, amortecimento e rigidez
    % - tt: vetor de tempo
    % Saídas:
    % - solucao: xex

    N = length(x0);
    Nt = length(tt);
    A = V*D*V';
    
    s = diag(D); %pego a diagonal da matriz D, pois quero ela em vetor
    N = length(s); %pegando o len do s, temos número de andares(número de autovalores)
    Nt = length(tt);
    sig = -(c*s)/(2*m);
    om = (sqrt((4*m*k*s) - ((c*s).^2)))/(2*m); %aqui eu uso -delta ,  pois delta < 0
    A = criaMatrizA(N);
    G = -(omf.^2)*m*eye(N) + (1i*omf*c + k)*A; %peguei da equação 18
<<<<<<< HEAD
    X = G \ (-(omf.^2)*(a1-1i*a2)*b);
=======
    X = G \ (-(omf.^2)*(a1-1i*a2)/2*b);
>>>>>>> 90e28d75e6d2dda91633080883f1ec821fa4a592
    xn1 = real(X); 
    xn2 = -imag(X);
    alfa = (V')*(x0 - xn1);
    beta = (V')*(v0-omf*xn2)-sig.*alfa; %peguei da equação 21
    xex = zeros(N,Nt); %linhas são os andares, colunas são os instantes de tempo
    for j = 1:Nt 
        t = tt(j);
<<<<<<< HEAD
        q = alfa.*exp(sig*t).*cos(om*t) + (beta./om).*exp(sig*t).*sin(om*t); %função exp() = euler elevado a algo
=======
        q = alfa .* exp(sig * t) .* cos(om .* t) + (beta ./ om) .* exp(sig * t) .* sin(om .* t); % função exp = euler elevado a algo
>>>>>>> 90e28d75e6d2dda91633080883f1ec821fa4a592
        xex(:,j) = V*q + xn1.*cos(omf.*t) + xn2.*sin(omf.*t);
    end

end

function f = funcf(t,a1,a2,omf,b,V,D,m,c,k,y)
    
    %a equação é: ma + cAv + kAx = bug
    %temos que A = V*D*V'
    %logo: ma + cVDV'v + kVDV'x = bug

    %além disso, sabemos que y = [x0, ..., xn, v0, ..., vn]
    %queremos f = dy/dt = [v0, ..., vn, a0, ..., an]

    N = length(y)/2;

    x = y(1:N);
    v = y(N+1:2*N);

    fextPorMassa = -((omf^2)/m)*b*(a1*cos(omf*t) + a2*sin(omf*t));

    a = (-c * (V * (D * (V' * v))) - k * (V * (D * (V' * x)))) / m + fextPorMassa;

    f = [v; a];

end

function yy = funcEuler(y0,tt,a1,a2,omf,b,V,D,m,c,k)
% Realiza a integracao das equacoes do sistema de EDOs de primeira ordem:
% y'(t) = f(t,y(t))
% com condicao inicial y0, sobre o vetor de tempo "tt"

yy = zeros(length(y0),length(tt));
yy(:,1) = y0;
h = tt(2) - tt(1);
for i = 2:length(tt)
    k1 = funcf(tt(i-1), a1, a2, omf, b, V, D, m, c, k, yy(:, i-1));
    yy(:,i) = yy(:, i-1) + h*k1;
end
end


function yy = funcPontoMedio(y0,tt,a1,a2,omf,b,V,D,m,c,k)
% Realiza a integracao das equacoes do sistema de EDOs de primeira ordem:
% y'(t) = f(t,y(t))
% com condicao inicial y0, sobre o vetor de tempo "tt"
yy = zeros(length(y0),length(tt));
yy(:,1) = y0;
h = tt(2) - tt(1);
for i = 2:length(tt)
%k1 = % ...
%k2 = % ...
% yy(:,i) = % ...
end
end


function yy = funcRK4(y0,tt,a1,a2,omf,b,V,D,m,c,k)
% Realiza a integracao das equacoes do sistema de EDOs de primeira ordem:
% y'(t) = f(t,y(t))
% com condicao inicial y0, sobre o vetor de tempo "tt"
yy = zeros(length(y0),length(tt));
yy(:,1) = y0;
h = tt(2) - tt(1);
for i = 2:length(tt)

    k1 = funcf(tt(i-1), a1, a2, omf, b, V, D, m, c, k, yy(:, i-1));
    k2 = funcf(tt(i-1) + h/2, a1, a2, omf, b, V, D, m, c, k, yy(:, i-1) + h/2*k1);
    k3 = funcf(tt(i-1) + h/2, a1, a2, omf, b, V, D, m, c, k, yy(:, i-1) + h/2*k2);
    k4 = funcf(tt(i-1) + h, a1, a2, omf, b, V, D, m, c, k, yy(:, i-1) + h*k3);

    yy(:,i) = yy(:,i-1) + h/6*(k1 + 2*k2 + 2*k3 + k4);
end
end