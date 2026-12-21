prob_id   = 3
framework = 3
dimension = 2
r_0       = 1
theta = 1.0

potassium
  global
    enable_delay   = 0.0
  end
  B1
    grow_neg_virus = 1.3333333333333333
    grow_block     = 1.0
  end
  B2
    grow_neg       = 1
    grow_block     = 0.0
  end
  P
    grow_neg       = 1
    diffusion      = 0.10000000000000001
    slope          = 0.5
    threshold      = 1.0986122886681098
    burst          = 1
  end
  V
    grow_neg       = 1
    diffusion      = 0.10000000000000001
    init_num       = 1.0000000000000001e-05
    init_eps       = 0.0001
    init_ell = -0.1
    burst          = 4
    burst_block    = 1.0
  end
end

Nx             = 100
Tinit          = 0.0
Tterm = 30
dt_init        = 0.0025
dt_max         = 0.0025
dt_min         = 0.0025
dt_growth      = 1.0
max_iter       = 10000000

assemble       = 1
time_method    = 0
newton_iter    = 100
newton_tol     = 1e-14
lsysType       = DIR
lsysPrint      = 0
newton_display = 0
silence_screen = 1

Tfreq          = 0.25
outputDataFile = sol.dat
radiusDataFile = rad.dat
