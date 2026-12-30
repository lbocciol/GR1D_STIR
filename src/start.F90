! -*-f90-*-
subroutine start

  use GR1D_module
  use ppm
#if HAVE_LEAK_ROS
  use leakage_rosswog, only: initialize_leakage_rosswog
#endif
#ifdef HAVE_HDF5_OUTPUT
  use hdf5_output_utils
#endif
  implicit none

  character(len=1024) cpstring
  character(len=1024) rmstring
  logical :: outdirthere
  integer :: num_args
#ifdef HAVE_HDF5_OUTPUT
  character(len=256) :: rfile
  logical :: restart_in_outdir, xg_there, dat_there
#endif

  num_args = command_argument_count()
  if ( num_args .eq. 0 ) then
    input_file = "parameters"
  else
    call getarg(1,input_file)
  endif

  write(*,*) "Parsing input file..."
  
  !this time to get details of arrays sizes etc
  call input_parser

  if (do_turbulence .and. do_rotation) then
    stop 'Not yet tested with both rotation and turbulence! :/'
  endif

  if(eoskey.eq.3) then
#if HAVE_NUC_EOS
     ! Ott EOS routines: read table
     call readtable(eos_table_name)
     call get_extrema_EoS_table( EoS_rhomin, EoS_rhomax, &
         EoS_yemin, EoS_yemax, EoS_tempmin, EoS_tempmax )

#else
     stop "start.F90: NUC_EOS code not present but want eoskey=3"
#endif
  endif

  !total zones
  n1 = radial_zones+ghosts1*2

  n_cons = 6
  
  !allocate & initialize variables
  call allocate_vars
  call initialize_vars

  !this time to set all variables requested values
  call input_parser

  ! initialize_vars resets the switches: only after the last reading of the parameters
  M1_carry_j = do_rotation.and.GR.and.do_M1.and.M1_rotation_level.ge.2
  if (M1_carry_j) write(*,*) "M1 with rotation: neutrinos carry angular momentum, energies shift (M1_rotation_level = 2)"
  write(*,*) "Your job name: ", trim(adjustl(jobname))
  write(*,*) "Using ", radial_zones, " radial zones and ", ghosts1, " ghosts zones"
  write(*,*) "Using ",trim(adjustl(reconstruction_method))," reconstruction"
  write(*,*) "Using ",trim(adjustl(flux_type)), " for hydro"

  ! check if output directory exists
#if __INTEL_COMPILER
  inquire(directory=trim(adjustl(outdir)),exist=outdirthere)
#else
  inquire(file=trim(adjustl(outdir)),exist=outdirthere)
#endif
  if(.not.outdirthere) then
     write(6,*) "*** Output directory does not exist! Please mkdir the output directory!"
     write(6,*) trim(adjustl(outdir))
     stop "Aborting!"
  endif

#ifdef HAVE_HDF5_OUTPUT
  ! restart from a file in the output directory: keep the directory and append to xg.h5/dat.h5
  ! (cut back to the restart time once it is read, see hdf5_truncate_after). The file name is
  ! looked up in outdir, so relative and absolute paths both work
  restart_in_outdir = .false.
  if (do_restart) then
     rfile = trim(adjustl(restart_file_name))
     inquire(file=trim(adjustl(outdir))//"/"//trim(rfile(index(rfile,'/',back=.true.)+1:)), &
          exist=restart_in_outdir)
  endif

  if (restart_in_outdir) then
     inquire(file=trim(adjustl(outdir))//"/xg.h5",exist=xg_there)
     inquire(file=trim(adjustl(outdir))//"/dat.h5",exist=dat_there)
     if (xg_there .and. dat_there) then
        hdf5_append_mode = .true.
        write(*,*) "Restart file is in the output directory: not wiping it, appending to xg.h5 and dat.h5"
     else if (xg_there .or. dat_there) then
        write(*,*) "*** Restart in the output directory, but only one of xg.h5 and dat.h5 is there"
        write(*,*) trim(adjustl(outdir))
        stop "Aborting!"
     else
        write(*,*) "Restart file is in the output directory: not wiping it, new xg.h5 and dat.h5"
     endif
     ! a finished run's marker would be stale
     rmstring="rm -f "//trim(adjustl(outdir))//"/done"
     call system(rmstring)
     ! keep the parameter file of the first run
     cpstring="cp "//trim(adjustl(input_file))//" "//trim(adjustl(outdir)) &
          //"/parameters.restart"
     call system(cpstring)
  else
#endif
  ! wipe output directory
  rmstring="rm -rf "//trim(adjustl(outdir))//"/*"
  call system(rmstring)
  ! copy parameter file
  cpstring="cp "//trim(adjustl(input_file))//" "//trim(adjustl(outdir)) &
      //"/parameters"
  call system(cpstring)
#ifdef HAVE_HDF5_OUTPUT
  endif
#endif

#ifdef HAVE_HDF5_OUTPUT
  write(*,*) "Initializing HDF5 output"
  call hdf5_output_init()
#endif
  !setup dumping variables
  tdump_scalar = dtout_scalar
  tdump = dtout
  tdump_restart = 0.0d0 !make a restart file at the beginning
  
  time = 0.0d0
  time_c = 0.0d0
  nt = 0

  OutputFlag = .false.
  OutputFlagScalar = .false.

  !setting up initial data
  call problem

  !Collapse specific setups
  if(initial_data.eq."Collapse") then
     write(*,*) "Finding envelope binding energy"
     call map_envelope_binding_energy(profile_name)
     write(*,*) "Finding accretion radii"
     call findaccretionradii
  endif

  if(reconstruction_method.eq.'ppm'.or.M1_phase1_reconstruction.eq.'ppm' &
       .or.M1_phase2_reconstruction.eq.'ppm'.or.M1_phase3_reconstruction.eq.'ppm') then
     write(*,*) "Setting up PPM coefficients"
     call ppm_coefficients
  endif

  !setup dynamic output control
  if(dynamic_output_control) then
     call output_control
  endif

  if(do_M1) then
     write(*,*) "Setting up M1 transport"
     if (M1_control_flag) then
        call M1_control
     endif
     call M1_init
  endif

  ! Do extra things for calculating BV frequency
  if(eoskey.eq.3) then
#if HAVE_NUC_EOS
     ! Ott EOS routines: read table
     call Calculate_additional_derivs
#else
     stop "start.F90: NUC_EOS code not present but want eoskey=3"
#endif
  endif

  !if leaking, initialize variables etc.
#if HAVE_LEAK_ROS
  call initialize_leakage_rosswog
#endif

  !if doing restart here is where we call to read in file.
  if (do_restart) then
     write(*,*) "Doing restart: ", restart_file_name
     call restart_init_h5
#ifdef HAVE_HDF5_OUTPUT
     ! drop what the old run wrote after the restart time
     if (hdf5_append_mode) call hdf5_truncate_after(time, bounce, t_bounce)
#endif
     !warning, this will adjust out put times
     if (force_restart_output) then
        tdump_restart = time+dtout_restart
        tdump = time
        tdump_scalar = time
     endif
     if (M1_control_flag) then
        call M1_control
     endif
     call restart_output_h5
  endif

end subroutine start
