%% PROYECTO III - DECISOR BINARIO EN CANALES ADITIVOS
% Universidad del Cauca - Comunicaciones Digitales
% Canales: uniforme, gaussiano y laplaciano.
% RF2: simulacion del transmisor, los canales y el decisor.
% RF3: BER teorica/simulada y densidad de Y antes del decisor.
% No requiere Communications Toolbox ni Statistics Toolbox.

clear; clc; close all;
rng(2026);                         % Semilla para reproducir los resultados

%% 1. PARAMETROS DEL SISTEMA
N = 1e6;                           % Numero de bits por cada SNR y canal
lambda = 1;                        % Amplitud de los simbolos antipodales
x0 = -lambda;                      % Simbolo asociado al bit 0
x1 = lambda;                       % Simbolo asociado al bit 1
umbral = (x0 + x1)/2;              % Decisor de distancia minima
Eb = lambda^2;                     % Energia media en el modelo discreto

SNR_dB = -10:0.5:12;               % SNR en decibelios
SNR = 10.^(SNR_dB/10);             % SNR en escala lineal
varianza = Eb./SNR;                % Varianza comun a los tres canales

SNR_pdf_dB = [0 6];                % SNR para las graficas de densidad
N_pdf = min(2e5,N);                % Muestras guardadas para histogramas
Y_pdf = cell(numel(SNR_pdf_dB),3);

%% 2. GENERACION DE BITS Y TRANSMISION BINARIA
% Los bits son independientes y P(bit=0)=P(bit=1)=0.5.
bits = randi([0 1],1,N);
X = x0 + (x1-x0)*bits;             % 0 -> -lambda; 1 -> +lambda

%% 3. RESERVA DE MEMORIA PARA LOS RESULTADOS
% Columnas: 1 = uniforme, 2 = gaussiano, 3 = laplaciano.
M = numel(SNR_dB);
BER_sim = zeros(M,3);
num_errores = zeros(M,3);
var_medida = zeros(M,3);
media_medida = zeros(M,3);

%% 4. SIMULACION DE LOS TRES CANALES
% Se cambia la varianza del ruido, no la amplitud de los simbolos.
% Para cada SNR los tres canales tienen IDENTICA varianza teorica.
for k = 1:M
    sigma2 = varianza(k);
    sigma = sqrt(sigma2);

    % Parametros de las tres distribuciones de ruido.
    alpha = sqrt(3*sigma2);        % Uniforme: var(Z) = alpha^2/3
    b = sqrt(sigma2/2);            % Laplaciano: var(Z) = 2*b^2

    for c = 1:3
        switch c
            case 1
                % Ruido uniforme en [-alpha, alpha].
                Z = alpha*(2*rand(1,N)-1);
            case 2
                % Ruido gaussiano de media cero y varianza sigma2.
                Z = sigma*randn(1,N);
            case 3
                % Ruido laplaciano por transformacion inversa de la CDF.
                U = rand(1,N);
                U = max(eps,min(1-eps,U)); % Evita log(0) en los extremos
                U = U-0.5;
                Z = -b*sign(U).*log(1-2*abs(U));
        end

        % Canal aditivo: la muestra recibida contiene simbolo y ruido.
        Y = X + Z;

        % Decisor por distancia minima: elegir el simbolo mas cercano.
        % Y < umbral -> bit 0; Y >= umbral -> bit 1.
        bits_rx = Y >= umbral;

        % BER experimental: errores observados / total de bits.
        num_errores(k,c) = nnz(bits_rx ~= bits);
        BER_sim(k,c) = num_errores(k,c)/N;

        % Verificacion estadistica de la media y varianza del ruido.
        media_medida(k,c) = mean(Z);
        var_medida(k,c) = var(Z,1);

        % Guardar muestras recibidas ANTES del decisor para RF3.b.
        j = find(abs(SNR_dB(k)-SNR_pdf_dB)<1e-9,1);
        if ~isempty(j)
            Y_pdf{j,c} = Y(1:N_pdf);
        end
    end
end

%% 5. BER TEORICA (RESULTADOS ANALITICOS DEL RF1)
% gamma = SNR = lambda^2 / sigma2. Se usa erfc para evitar qfunc.
BER_U = max(0,0.5*(1-sqrt(SNR/3)));
BER_G = 0.5*erfc(sqrt(SNR/2));
BER_L = 0.5*exp(-sqrt(2*SNR));
BER_teo = [BER_U(:), BER_G(:), BER_L(:)];

% Malla fina para trazar las curvas teoricas y el corte exacto uniforme.
SNR_corte_dB = 10*log10(3);
SNR_fina_dB = sort(unique([linspace(min(SNR_dB),max(SNR_dB),1000), SNR_corte_dB]));
gamma_fina = 10.^(SNR_fina_dB/10);
BER_fina = [max(0,0.5*(1-sqrt(gamma_fina/3))); ...
            0.5*erfc(sqrt(gamma_fina/2)); ...
            0.5*exp(-sqrt(2*gamma_fina))]';
BER_fina(SNR_fina_dB>=SNR_corte_dB,1) = 0;

%% 6. RF3.a - GRAFICA BER VS SNR (ESCALA LOGARITMICA)
nombres = {'Uniforme','Gaussiano','Laplaciano'};
% Colores de las curvas teoricas
colores = [0     0.447 0.741;    % Azul
    0.850 0.325 0.098;    % Naranja
    0.466 0.674 0.188];   % Verde

% Colores de los puntos simulados
colores_sim = [0.494 0.184 0.556;   % Morado
    0.850 0.000 0.000;   % Rojo
    0.000 0.750 0.850];  % Celeste
marcas = {'o','s','^'};
figure('Name','RF3.a - BER vs SNR','Color','w');
hold on; grid on; box on;
for c = 1:3
    % log(0) no existe: los ceros se omiten SOLO en esta grafica.
    teo = BER_fina(:,c); teo(teo<=0) = NaN;
    sim = BER_sim(:,c); sim(sim<=0) = NaN;
    semilogy(SNR_fina_dB,teo,...
        'Color',colores(c,:),...
        'LineWidth',1.8,...
        'DisplayName',[nombres{c} ' teorico']);

    semilogy(SNR_dB,sim,marcas{c},...
        'Color',colores_sim(c,:),...
        'MarkerFaceColor',colores_sim(c,:),...
        'MarkerSize',5,...
        'LineStyle','none',...
        'DisplayName',[nombres{c} ' simulado']);
end
set(gca,'YScale','log');
xline(SNR_corte_dB,'--k','Corte uniforme','HandleVisibility','off');
xlabel('SNR (dB)'); ylabel('BER');
title('BER teorica y simulada: tres canales aditivos');
legend('Location','southwest');
xlim([min(SNR_dB) max(SNR_dB)]); ylim([0.5/N 1]);

%% 7. GRAFICA COMPLEMENTARIA - BER EN ESCALA LINEAL
% Permite ver los ceros reales del canal uniforme sin inventar valores.
figure('Name','BER - Escala lineal','Color','w');
hold on; grid on; box on;
for c = 1:3
    plot(SNR_fina_dB,BER_fina(:,c),...
        'Color',colores(c,:),...
        'LineWidth',1.8,...
        'DisplayName',[nombres{c} ' teorico']);

    plot(SNR_dB,BER_sim(:,c),marcas{c},...
        'Color',colores_sim(c,:),...
        'MarkerFaceColor',colores_sim(c,:),...
        'MarkerSize',5,...
        'LineStyle','none',...
        'DisplayName',[nombres{c} ' simulado']);
end
xline(SNR_corte_dB,'--k','Corte uniforme','HandleVisibility','off');
xlabel('SNR (dB)'); ylabel('BER');
title('BER en escala lineal: incluye BER = 0');
legend('Location','northeast');
xlim([min(SNR_dB) max(SNR_dB)]); ylim([-0.01 0.5]);

%% 8. RF3.b - DENSIDAD DE PROBABILIDAD DE Y = X + Z
% f_Y(y) = 0.5*f_Z(y-x0) + 0.5*f_Z(y-x1).
% Se compara el histograma normalizado con la densidad teorica.
% Las dos curvas condicionales tambien ayudan a identificar los errores.
for j = 1:numel(SNR_pdf_dB)
    k = find(abs(SNR_dB-SNR_pdf_dB(j))<1e-9,1);
    if isempty(k)
        warning('La SNR de densidad debe estar incluida en SNR_dB.');
        continue;
    end
    sigma2 = varianza(k);
    sigma = sqrt(sigma2);
    alpha = sqrt(3*sigma2);
    b = sqrt(sigma2/2);

    % Eje horizontal y bordes comunes para comparar los tres canales.
    limite = max(abs([x0 x1]))+6*sigma;
    y = linspace(-limite,limite,3000);
    bordes = linspace(-limite,limite,121);

    figure('Name',sprintf('RF3.b - Densidad a %g dB',SNR_pdf_dB(j)),'Color','w');
    for c = 1:3
        switch c
            case 1
                % Densidad uniforme desplazada por cada simbolo.
                f0 = double(abs(y-x0)<=alpha)/(2*alpha);
                f1 = double(abs(y-x1)<=alpha)/(2*alpha);
            case 2
                % Densidad gaussiana desplazada por cada simbolo.
                f0 = exp(-(y-x0).^2/(2*sigma2))/sqrt(2*pi*sigma2);
                f1 = exp(-(y-x1).^2/(2*sigma2))/sqrt(2*pi*sigma2);
            case 3
                % Densidad laplaciana desplazada por cada simbolo.
                f0 = exp(-abs(y-x0)/b)/(2*b);
                f1 = exp(-abs(y-x1)/b)/(2*b);
        end
        fY = 0.5*f0 + 0.5*f1;

        subplot(3,1,c); hold on; grid on; box on;
        % Histograma de TODAS las muestras Y (antes del decisor).
        histogram(Y_pdf{j,c},bordes,'Normalization','pdf',...
            'FaceColor',colores(c,:),'FaceAlpha',0.25,'EdgeColor','none',...
            'DisplayName','Histograma de Y');
        plot(y,fY,'k','LineWidth',1.7,'DisplayName','f_Y teorica');
        % Densidades condicionales ponderadas por P(X=x_i)=0.5.
        plot(y,0.5*f0,'--b','LineWidth',1.1,'DisplayName','0.5 f_{Y|X=x_0}');
        plot(y,0.5*f1,'--r','LineWidth',1.1,'DisplayName','0.5 f_{Y|X=x_1}');
        xline(umbral,'--k','Umbral = 0','LineWidth',1.3,'HandleVisibility','off');
        xlabel('Muestra recibida y'); ylabel('Densidad');
        title(sprintf('%s | SNR = %g dB | Varianza = %.4g',...
            nombres{c},SNR_pdf_dB(j),sigma2));
        xlim([-limite limite]);
        legend('Location','northeast');
    end
end

%% 9. TABLAS DE RESULTADOS Y COMPROBACION DE VARIANZAS
Resultados = table(SNR_dB(:),varianza(:),...
    BER_teo(:,1),BER_sim(:,1),BER_teo(:,2),BER_sim(:,2),...
    BER_teo(:,3),BER_sim(:,3),'VariableNames',...
    {'SNR_dB','Varianza','BER_U_teo','BER_U_sim','BER_G_teo','BER_G_sim',...
    'BER_L_teo','BER_L_sim'});

disp('========== RESULTADOS BER ==========' );
disp(Resultados);

% Se muestran los resultados de varianza medida para los tres canales.
Comprobacion = table(SNR_dB(:),varianza(:),var_medida(:,1),...
    var_medida(:,2),var_medida(:,3),'VariableNames',...
    {'SNR_dB','Var_teorica','Var_U','Var_G','Var_L'});
disp('========== VERIFICACION DE VARIANZAS ==========' );
disp(Comprobacion);

fprintf('\nProbabilidad empirica del bit 1: %.5f\n',mean(bits));
fprintf('Umbral de decision: %.2f\n',umbral);
fprintf('Corte teorico del canal uniforme: %.4f dB\n',SNR_corte_dB);
fprintf('Bits por punto y canal: %d\n',N);
fprintf('Resolucion de BER simulada: %.1e\n',1/N);
fprintf(['Los puntos con BER simulada = 0 indican que no se observaron errores.\n' ...
         'En el uniforme, SNR >= 10*log10(3) implica BER teorica = 0.\n']);

% Opcional: descomentar para exportar resultados a archivos CSV.
% writetable(Resultados,'Resultados_BER.csv');
% writetable(Comprobacion,'Verificacion_varianzas.csv');
