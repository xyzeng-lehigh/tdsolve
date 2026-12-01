// Paper Sec.2 test: paper theta=1, delta=1, gamma3=1, gamma4=0.5, d3=d4=0.01, a=1, c0=1, h0~1
// V burst = b (paper b, since ie_ratio absent -> rho=1). R0 = b/2. b=4 -> R0=2, lambda+ = 0.5616
// Measure growth of the integral of (B2+V) over the domain.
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
    grow_neg       = 1.0
    grow_block     = 0.0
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
    init_num    = 1.0e-8
    burst       = 4.0
    burst_block = 1.0
  end
end
Nx = 100
Tinit = 0.0
Tterm = 20.0
dt_init = 0.01
dt_max = 0.01
dt_min = 0.01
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
Tfreq = 1.0
outputDataFile = sol.dat
radiusDataFile = rad.dat
