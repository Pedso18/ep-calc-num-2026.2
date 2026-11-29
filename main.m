%alunos da entrega:

%Gustavo Coutinho Emilião Pinto 17864621
%Júlia Arakaki Yoshimatsu 17901326
%Pedro Paulo Lima Soares 16897028

% --- RESOLUÇÃO DO SISTEMA "LIVRE" --- %

%valores base

N = 8; %número de andares do prédio
m = 1; %massa dos andares
c = 0; %coeficiente de amortecimento
k = 1; %coeficiente de elasticidade

%nusp = 178646211790132616897028;
%nusp = 17864621; %gustavo
nusp = 17901326; %júlia
%nusp = 16897028; %pedro

x0 = zeros(N, 1); %posição inicial

for i = 1:N
    x0(N-i+1) = (rem(nusp,10))/10; %o indice n-i+1 garante que seja o nusp na ordem certa
    nusp = floor(nusp / 10);
end

v0 = zeros(N, 1); %velocidade inicial

dt = 0.01; %delta t entre cada instante a ser considerado
t_final = 50; %instante fim da simulação
tt = 0:dt:t_final; %vetor construído a partir de ambas informações a cima

a1 = 0;
a2 = 0;
omf = 1;

%matrizes do enunciado

A = criaMatrizA(N); %cria a matriz A, como descrita no enunciado
M = eye(N) * m;
C = c * A;
K = k * A;
b = diag(M);

[D,V] = Espectral(N);

s = diag(D); 

%lembrar: delta_i = -4s_i quando c = 0, k = m = 1
%já que s_i > 0 delta_i < 0 sempre
%então, sigma_i = 0 e omega_i = sqrt(s_i) isso sai da fórmula do lamda
%assim, é conveniente para animação utilizar x0 = v_i e v0 = 0
%com o intuito de ter alfa_i = 1 e beta_i = 0
%de modo que x_hi = v_icos(omega_i*t)
%portanto, a seguir está a animação dos N modos naturais de vibração no
%caso em que c = 0 e k = m = 1

%descomentar a seguir se estiver demorando demais para animar os modos
tt = 0:dt:10;

for i = 1:N    
    Xmodo = V(:,i) * cos(sqrt(s(i)) * tt);   % coluna x linha = matriz N x Nt    
    animacao(Xmodo, tt, 1, 0, 0, sprintf('Modo %d', i)); 
end

tt = 0:dt:t_final;

xex = SolExata(x0,v0,a1,a2,omf,b,V,D,m,c,k,tt);

solEuler = funcEuler([x0; v0],tt,a1,a2,omf,b,V,D,m,c,k);
solPontoMedio = funcPontoMedio([x0; v0],tt,a1,a2,omf,b,V,D,m,c,k);
solRK4 = funcRK4([x0; v0],tt,a1,a2,omf,b,V,D,m,c,k);

eEuler = calculaEnergia(solEuler, M, K);
ePontoMedio = calculaEnergia(solPontoMedio, M, K);
eRk4 = calculaEnergia(solRK4, M, K);

%grafico das posições no caso livre
figure('Name', 'Posição - Caso Livre', 'NumberTitle', 'off');
plot(tt, xex(1, :), tt, solEuler(1, :), tt, solPontoMedio(1, :), tt, solRK4(1, :));
legend('Exato', 'Euler', 'Ponto Médio', 'RK4');
xlabel('Tempo (s)'); ylabel('X Primeiro Andar');

%grafico das energias no caso livre
figure('Name', 'Energia - Caso Livre', 'NumberTitle', 'off');
plot(tt, eEuler/eRk4(1), tt, ePontoMedio/eRk4(1), tt, eRk4/eRk4(1));
yline(1, '--k', 'Exata');
legend('Euler', 'Ponto Médio', 'RK4', 'Conservação Exata');
xlabel('Tempo (s)'); ylabel('E(t) / E(0)');

% --- RESOLUÇÃO DO SISTEMA "FORÇADO" --- %

%valores base

%unico valor que altera aqui é o c
c = 0.1; %coeficiente de amortecimento

%posicao e velocidade inicial já foi setada antes

%informações do tempo já setadas antes

%setamos o a1 e a2 corretamente
a1 = 1;
a2 = 0;
omf = 1;

%unica matriz alterada é a b
b = zeros(N, 1);
b(1) = 1;

[D,V] = Espectral(N);

xex = SolExata(x0,v0,a1,a2,omf,b,V,D,m,c,k,tt);

solRk4Livre = solRK4; %salva para fazer a animação dos dois casos

solEuler = funcEuler([x0; v0],tt,a1,a2,omf,b,V,D,m,c,k);
solPontoMedio = funcPontoMedio([x0; v0],tt,a1,a2,omf,b,V,D,m,c,k);
solRK4 = funcRK4([x0; v0],tt,a1,a2,omf,b,V,D,m,c,k);

eEuler = calculaEnergia(solEuler, M, K);
ePontoMedio = calculaEnergia(solPontoMedio, M, K);
eRk4 = calculaEnergia(solRK4, M, K);

%grafico das posições no caso forçado
figure('Name', 'Posição - Caso Forçado', 'NumberTitle', 'off');
plot(tt, xex(1, :), tt, solEuler(1, :), tt, solPontoMedio(1, :), tt, solRK4(1, :));
legend('Exato', 'Euler', 'Ponto Médio', 'RK4');
xlabel('Tempo (s)'); ylabel('X Primeiro Andar');

%grafico das energias no caso forçado
figure('Name', 'Energia - Caso Forçado', 'NumberTitle', 'off');
plot(tt, eEuler/eRk4(1), tt, ePontoMedio/eRk4(1), tt, eRk4/eRk4(1));
legend('Euler', 'Ponto Médio', 'RK4');
xlabel('Tempo (s)'); ylabel('E(t) / E(0)');

%animacao(solRk4Livre(1:N, :), tt, omf, a1, a2, "Animação Caso Livre"); %
%descomentar se quiser animar o caso livre também (acho mais chato)
animacao(solRK4(1:N, :), tt, omf, a1, a2, "Animação Caso Forçado");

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
    V(2, v) = (2 - autoValores(v));
    norma = 1 + (V(2, v))^2;
    for i = 3:N
        V(i, v) = (2 - autoValores(v))*V(i-1, v) - V(i-2, v);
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

    s = diag(D); %pego a diagonal da matriz D, pois quero ela em vetor
    N = length(x0); %pegando o len do x0, temos número de andares(número de autovalores)
    Nt = length(tt);
    sig = -(c*s)/(2*m);
    om = (sqrt((4*m*k*s) - ((c*s).^2)))/(2*m); %aqui eu uso -delta ,  pois delta < 0
    A = criaMatrizA(N);
    G = -(omf.^2)*m*eye(N) + (1i*omf*c + k)*A; %peguei da equação 18
    X = G \ (-(omf.^2)*(a1-1i*a2)*b);
    xn1 = real(X); 
    xn2 = -imag(X);
    alfa = (V')*(x0 - xn1);
    beta = (V')*(v0-omf*xn2)-sig.*alfa; %peguei da equação 21
    xex = zeros(N,Nt); %linhas são os andares, colunas são os instantes de tempo
    for j = 1:Nt 
        t = tt(j);
        q = alfa.*exp(sig*t).*cos(om*t) + (beta./om).*exp(sig*t).*sin(om*t); %função exp() = euler elevado a algo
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
    k1 = funcf(tt(i-1), a1, a2, omf, b, V, D, m, c, k, yy(:, i-1));
    k2 = funcf(tt(i-1) + h/2,a1,a2,omf,b,V,D,m,c,k, yy(:,i-1) + h/2*k1);
    yy(:,i) = yy(:,i-1) + h*k2;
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

function E = calculaEnergia(yy, M, K)

N = size(yy, 1) / 2; % numero de linhas de yy
Nt = size(yy, 2); % numero de colunas de yy
E = zeros(1, Nt); %% array que irá guardar a quantidade de energia mec em cada instante

for j = 1:Nt
    x = yy(1:N, j);
    v = yy(N+1:2*N, j);
    E(j) = 0.5 * (v' * M * v) + 0.5 * (x' * K * x); % primeiro a energia cinética e depois a elástica
end
end

function animacao(X, tt, omf, a1, a2, titulo)

Nt = length(tt);
N = length(X(:, 1));

ug = a1 * cos(omf * tt) + a2 * sin(omf * tt); %posição do solo
infoX = [ug; X + ug];  %a primeira linha é apenas o solo, já a partir da segunda é os andares, que devem acompanhar também o deslocamento do solo
alturas = 0:N; %aqui, a altura de cada andar, que corresponde simplesemente do solo 0 até o andar N na altura N

%inicia a figura e os eixos
figure('Name', titulo, 'NumberTitle', 'off');
plotGrafico = plot(infoX(:, 1), alturas, '-o', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b');
grid on;
xlabel('Deslocamento Horizontal (m)');
ylabel('Andar');

%para facilitar a visualização, aqui conseguimos normalizar os gráficos,
%depois de uma analise do valor maximo que exibira nos eixos

maxX = max(abs(infoX(:))) * 1.2; % *1.2 dá uma margem para o gráfico

xlim([-maxX, maxX]);
ylim([-0.5, N + 0.5]); %também dá uma margem bonita

dt = tt(2) - tt(1);

for j = 1:Nt

    plotGrafico.XData = infoX(:, j); %atualiza o valor que deve ser plotado em x
    %isso é mais eficiente que chamar plot toda vez.

    title(sprintf('Tempo: %.2f s', tt(j))); %atualiza o título do gráfico

    drawnow; %redesenha
    % pause(dt); %um delay (descomentar apenas se estiver rapido demais)
end

end