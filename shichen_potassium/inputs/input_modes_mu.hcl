// Input for modes_mu.py: R0 = 2 case of Sec. 2 with a small point source (linear regime)
prob_id   = 3
framework = 3
dimension = 1
r_0       = 1.0
theta     = 1.0
potassium
  global
    enable_delay = 0.0
  end
  B1
    grow_neg_virus = 1.0
    grow_block     = 1.0
  end
  B2
    grow_neg   = 1.0
    grow_block = 0.0
  end
  P
    grow_neg  = 0.5
    diffusion = 0.01
    slope     = 4.0
    threshold = 25.0
    burst     = 1.0
  end
  V
    grow_neg    = 1.0
    diffusion   = 0.01
    init_num    = 1.0e-7
    burst       = 4.0
    burst_block = 1.0
  end
end
Nx = 100
Tinit = 0.0
Tterm = 12.0
dt_init = 0.02
dt_max = 0.02
dt_min = 0.02
dt_growth = 1.0
max_iter = 10000000
assemble = 1
time_method = 0
newton_iter = 100
newton_tol = 1.0e-10
lsysType = DIR
lsysPrint = 0
newton_display = 0
silence_screen = 1
Tfreq = 0.5
outputDataFile = sol.dat
radiusDataFile = rad.dat
