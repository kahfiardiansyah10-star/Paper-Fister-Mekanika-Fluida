function validasi_siphon()
% validasi_siphon.m
% Verifikasi independen solver RK4 Python menggunakan ode45 (MATLAB/GNU Octave).
% Menghitung Cd_teori lewat fzero dan mengintegrasikan dh/dt dengan Cd konstan = 0.3464.
% Kompatibel dengan MATLAB dan GNU Octave.

    %% 1. Struct parameter acuan (satu tempat konfigurasi)
    params = struct( ...
        'Dt',        0.240, ...      % diameter tangki (m)
        'd',         0.008, ...      % diameter dalam selang (m)
        'L',         1.500, ...      % panjang total selang (m)
        'h0',        0.280, ...      % tinggi muka air awal (m)
        'h_akhir',   0.020, ...      % batas akhir pengosongan (m)
        'dz_out',    0.300, ...      % elevasi keluar di bawah dasar tangki (m)
        'z_puncak',  0.450, ...      % tinggi puncak lengkungan (m)
        'K_minor',   1.10, ...       % jumlah koefisien rugi minor
        'rho',       998.0, ...      % rapat massa air 20 C (kg/m^3)
        'mu',        1.002e-3, ...   % viskositas dinamik air 20 C (Pa.s)
        'g',         9.81, ...       % percepatan gravitasi (m/s^2)
        'Cd_konstan', 0.3464, ...    % Cd acuan konstan untuk uji ode45
        'dt_out',    2.0, ...        % selang waktu ekspor (s)
        't_maks',    260.0 ...       % batas waktu integrasi (s)
    );

    At = 0.25 * pi * params.Dt^2;
    As = 0.25 * pi * params.d^2;

    %% 2. Iterasi f(Re) dengan fzero untuk Cd_teori pada H_eff acuan rata-rata
    H_eff_ref = 0.5 * (params.h0 + params.h_akhir) + params.dz_out;
    v_ideal_ref = sqrt(2.0 * params.g * H_eff_ref);

    residu_v = @(v) v - v_ideal_ref / sqrt(1.0 + faktor_gesek_darcy(params.rho * v * params.d / params.mu) * (params.L / params.d) + params.K_minor);
    v_ref = fzero(residu_v, [0.05 * v_ideal_ref, v_ideal_ref]);
    re_ref = params.rho * v_ref * params.d / params.mu;
    f_ref = faktor_gesek_darcy(re_ref);
    Cd_teori = 1.0 / sqrt(1.0 + f_ref * (params.L / params.d) + params.K_minor);

    %% 3. Integrasi ODE dh/dt dengan ode45 (Cd konstan = 0.3464) + event h = h_akhir
    k_konst = (params.Cd_konstan * As / At) * sqrt(2.0 * params.g);
    ode_rhs = @(~, h) -k_konst * sqrt(max(h + params.dz_out, 0.0));
    ev_func = @(~, h) event_batas_isap(h, params.h_akhir);

    opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'Events', ev_func);
    tspan = 0.0:params.dt_out:params.t_maks;
    [t_sol, h_sol, te, he, ~] = ode45(ode_rhs, tspan, params.h0, opts);

    if isempty(te)
        error('Event penghentian h = %.3f m tidak tercapai dalam t_maks = %.1f s.', params.h_akhir, params.t_maks);
    end
    t_selesai_matlab = te(1);
    h_selesai_matlab = he(1);

    %% 4. Ekspor ke data/matlab_hasil.csv (relatif terhadap root proyek)
    skrip_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(skrip_dir);
    out_path = fullfile(root_dir, 'data', 'matlab_hasil.csv');

    fid = fopen(out_path, 'w');
    if fid < 0
        error('Gagal membuka berkas keluaran: %s', out_path);
    end
    fprintf(fid, '# Validasi silang MATLAB/Octave ode45 (RelTol=1e-10, AbsTol=1e-12)\n');
    fprintf(fid, '# Cd_teori_fzero=%.8f, f_ref=%.8f, Re_ref=%.4f\n', Cd_teori, f_ref, re_ref);
    fprintf(fid, '# Cd_ode45=%.6f, t_selesai_s=%.8f, h_event_m=%.8f\n', params.Cd_konstan, t_selesai_matlab, h_selesai_matlab);
    fprintf(fid, 't_s,h_m,h_mm,jenis\n');
    for i = 1:length(t_sol)
        label_baris = 'grid';
        if i == length(t_sol) && abs(t_sol(i) - t_selesai_matlab) < 1e-9
            label_baris = 'event';
        end
        fprintf(fid, '%.8f,%.10f,%.7f,%s\n', t_sol(i), h_sol(i), h_sol(i) * 1000.0, label_baris);
    end
    fclose(fid);

    fprintf('=== VALIDASI SILANG MATLAB/OCTAVE SELESAI ===\n');
    fprintf('Cd_teori (fzero)   : %.6f (Re = %.1f, f = %.6f)\n', Cd_teori, re_ref, f_ref);
    fprintf('t_selesai (ode45)  : %.6f s (h_event = %.6f mm)\n', t_selesai_matlab, h_selesai_matlab * 1000.0);
    fprintf('Berkas ekspor      : %s (%d baris)\n', out_path, length(t_sol));
end

function f = faktor_gesek_darcy(re)
    if re <= 1.0
        f = 64.0;
    elseif re <= 2300.0
        f = 64.0 / re;
    elseif re < 4000.0
        f_lam = 64.0 / 2300.0;
        f_turb = 0.3164 / (4000.0^0.25);
        w = (re - 2300.0) / (4000.0 - 2300.0);
        f = f_lam + w * (f_turb - f_lam);
    else
        f = 0.3164 / (re^0.25);
    end
end

function [value, isterminal, direction] = event_batas_isap(h, h_akhir)
    value = h - h_akhir;
    isterminal = 1;
    direction = -1;
end
