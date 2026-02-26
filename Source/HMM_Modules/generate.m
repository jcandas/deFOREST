cfg = coder.config('lib');
cfg.BuildConfiguration = 'Faster Runs';
cfg.CustomToolchainOptions.CompilerFlags = '-O3 -march=native';

codegen core
codegen core_optical
codegen core_radar

codegen -config cfg core
codegen -config cfg core_optical
codegen -config cfg core_radar
