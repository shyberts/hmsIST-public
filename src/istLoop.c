#include "util.h" 
#include "args.h"
#include "args_ist.h"
#include "fft.h"
#include "istLoop.h"
#include "sampling.h"

#define TRUE 1
#define FALSE 0


int	l2_test( int iterations, param_t* p, const char* lbl )
{
	int	test = ( iterations > 10 && p->l2_of_residual_now >= p->l2_of_residual_past );
//	fprintf( stderr, "test = %d, %f , %f\n", test, (p->l2_of_residual_now), (p->l2_of_residual_past) );

//	if ( test ) {
// fprintf( stderr, "Stop @ %s : l2_of_residual_past = %f l2_of_residual_now = %f\n", lbl, p->l2_of_residual_past, p->l2_of_residual_now );
//}

	return	test;
}

void	istLoop( void** fftw_mats, sampling_t Sampling, ivect_t *All, FILE* l2r_fp, int N, int N_iter, int N_init, arg_t arg, param_t* p)
{
	fftw_complex	*fftw_1D_in = NULL, *fftw_1D_fft = NULL, *fftw_1D_tmp = NULL, *fftw_1D_res = NULL, *fftw_1D_tmp2 = NULL;
	fftw_quart	*fftw_2D_in = NULL, *fftw_2D_fft = NULL, *fftw_2D_tmp = NULL, *fftw_2D_res = NULL, *fftw_2D_tmp2 = NULL;
	fftw_oct	*fftw_3D_in = NULL, *fftw_3D_fft = NULL, *fftw_3D_tmp = NULL, *fftw_3D_res = NULL, *fftw_3D_tmp2 = NULL;
	fftw_hex	*fftw_4D_in = NULL, *fftw_4D_fft = NULL, *fftw_4D_tmp = NULL, *fftw_4D_res = NULL, *fftw_4D_tmp2 = NULL;

	super_t	s;

	double	thresh = 0.0;

	int	i = 0;
	int	iteration;

	double	max_level_before = 0.0;
	double	max_level_now = 0.0;

	
	param_t	int_p;
	arg_t	int_arg;  

//	int_arg.ISTtype = &(arg.ISTtype);
	int_arg.IST = arg.IST;

//	int_arg.in_name = &(arg.in_name);
//	int_arg.out_name = &(arg.out_name);
//	int_arg.file_name = &(arg.file_name);
//	int_arg.fileformat = &(arg.fileformat);
//	int_arg.hmsFILE = &(arg.hmsFILE);
	int_arg.dim = arg.dim;
	int_arg.X_final = arg.X_final;

	int_arg.Y_final = arg.Y_final;
	int_arg.Z_final = arg.Z_final;
	int_arg.T_final = arg.T_final;
	int_arg.XYZ_auto = arg.XYZ_auto;
	int_arg.override_bounds = arg.override_bounds;
	int_arg.ref = arg.ref;
	int_arg.auto_ref = arg.auto_ref;
	int_arg.method = arg.method;
	int_arg.intZF = arg.intZF;
	int_arg.def = arg.def;
	int_arg.X_correct = arg.X_correct;
	int_arg.Y_correct = arg.Y_correct;
	int_arg.Z_correct = arg.Z_correct;
	int_arg.T_correct = arg.T_correct;
	int_arg.X_p0 = arg.X_p0;
	int_arg.Y_p0 = arg.Y_p0;
	int_arg.Z_p0 = arg.Z_p0;
	int_arg.T_p0 = arg.T_p0;
	int_arg.X_p1 = arg.X_p1;
	int_arg.Y_p1 = arg.Y_p1;
	int_arg.Z_p1 = arg.Z_p1;
	int_arg.T_p1 = arg.T_p1;

 //	int_arg.xp_name = arg.xp_name;
//	int_arg.yp_name = arg.yp_name;
 //	int_arg.zp_name = arg.zp_name;
 //	int_arg.tp_name = arg.tp_name;

	int_arg.NUA = arg.NUA;
	int_arg.swap_phases = arg.swap_phases;
	int_arg.alt_neg = arg.alt_neg;
	int_arg.ve = arg.ve;

	int_arg.start_zero = arg.start_zero;
	int_arg.override_incr = arg.override_incr;
	int_arg.i_mult = arg.i_mult;
	int_arg.e_mult = int_arg.e_mult;

	int_arg.itr= 0;

	s.Sampling = Sampling;
	s.All = All;
	s.l2r_fp = l2r_fp;
       	s.N = N;
	s.N_iter = N_iter;
	s.N_init = N_init;
	s.arg = int_arg;
       	s.p = &int_p;

	s.p->fn_end = p->fn_end;
	s.p->ft_end = p->ft_end;
	s.p->X_init = p->X_init;
	s.p->Y_init = p->Y_init;
	s.p->Z_init = p->Z_init;
	s.p->T_init = p->T_init;
	s.p->X_final = p->X_final;
	s.p->Y_final = p->Y_final;
	s.p->Z_final = p->Z_final;
	s.p->T_final = p->T_final;
	s.p->N_final = p->N_final;
	s.p->twoX_final = p->twoX_final;
	s.p->twoY_final = p->twoY_final;
	s.p->twoZ_final = p->twoZ_final;
	s.p->twoT_final = p->twoT_final;
	s.p->xExt = p->xExt;
	s.p->yExt = p->yExt;
	s.p->zExt = p->zExt;
	s.p->tExt = p->tExt;
	s.p->method = p->method;
	s.p->ve = p->ve;
	s.p->l2_of_residual_past = p->l2_of_residual_past;
	s.p->l2_of_residual_now = p->l2_of_residual_now;
	s.p->fft_partial = 0;
	s.p->fixX = p->fixX;
	s.p->fixY = p->fixY;
	s.p->fixZ = p->fixZ;
	s.p->fixT = p->fixT;
	s.p->fix_width = p->fix_width;


//fprintf( stderr, "p->fft_partial = %d, s.p->fft_partial = %d\n", p->fft_partial, s.p->fft_partial );

	p->l2_of_residual_past = 0.0;


	switch ( arg.dim ) {
		double 	temp;
		case 1:	{

			fftw_1D_in = (fftw_complex*) fftw_mats[0];
			fftw_1D_fft = (fftw_complex*) fftw_mats[1];
			fftw_1D_tmp = (fftw_complex*) fftw_mats[2];
			fftw_1D_res = (fftw_complex*) fftw_mats[3];
			fftw_1D_tmp2 = (fftw_complex*) fftw_mats[4];

			fftw_1D( fftw_1D_in, fftw_1D_res, FFTW_FORWARD, p, s );
			thresh = find_threshold_1D( fftw_1D_res, p );
			threshold_1D( fftw_1D_res, fftw_1D_fft, thresh, p );
		} break;
		case 2:	{
			fftw_2D_in = (fftw_quart*) fftw_mats[0];
			fftw_2D_fft = (fftw_quart*) fftw_mats[1];
			fftw_2D_tmp = (fftw_quart*) fftw_mats[2];
			fftw_2D_res = (fftw_quart*) fftw_mats[3];
			fftw_2D_tmp2 = (fftw_quart*) fftw_mats[4];

			fftw_2D( fftw_2D_in, fftw_2D_res, FFTW_FORWARD, p );
			thresh = find_threshold_2D( fftw_2D_res, p ); thresh *= arg.i_mult;
			threshold_2D( fftw_2D_res, fftw_2D_fft, thresh, p );
		} break;
		case 33: {
			fftw_3D_in = (fftw_oct*) fftw_mats[0];
			fftw_3D_fft = (fftw_oct*) fftw_mats[1];
			fftw_3D_tmp = (fftw_oct*) fftw_mats[2];
			fftw_3D_res = (fftw_oct*) fftw_mats[3];
			fftw_3D_tmp2 = (fftw_oct*) fftw_mats[4];

                         fftw_3D( fftw_3D_in, fftw_3D_res, FFTW_FORWARD, p );
                         thresh = find_threshold_3D( fftw_3D_res, p ); thresh *= arg.i_mult;
                         threshold_3D( fftw_3D_res, fftw_3D_fft, thresh, p );
                } break;

		case 3:	{
			fftw_3D_in = (fftw_oct*) fftw_mats[0];
			fftw_3D_fft = (fftw_oct*) fftw_mats[1];
			fftw_3D_tmp = (fftw_oct*) fftw_mats[2];
			fftw_3D_res = (fftw_oct*) fftw_mats[3];
			fftw_3D_tmp2 = (fftw_oct*) fftw_mats[4];

			fftw_3D( fftw_3D_in, fftw_3D_res, FFTW_FORWARD, p ); 
			thresh = find_threshold_3D( fftw_3D_res , p ); thresh *= arg.i_mult;
			threshold_3D( fftw_3D_res, fftw_3D_fft, thresh, p ); 
		} break;
		case 4:	{
			fftw_4D_in = (fftw_hex*) fftw_mats[0];
			fftw_4D_fft = (fftw_hex*) fftw_mats[1];
			fftw_4D_tmp = (fftw_hex*) fftw_mats[2];
			fftw_4D_res = (fftw_hex*) fftw_mats[3];
			fftw_4D_tmp2 = (fftw_hex*) fftw_mats[4];

			fftw_4D( fftw_4D_in, fftw_4D_res, FFTW_FORWARD, p );
			thresh = find_threshold_4D( fftw_4D_res, p ); thresh *= arg.i_mult;
			threshold_4D( fftw_4D_res, fftw_4D_fft, thresh, p );
		} break;
		default: {
			fprintf( stderr, "Unspecified case in init loop case statement in istLoop.c\n" );
			exit( 1 );
		} break;
	}

	N_init = Sampling.obtained.n;
	double	mult = (float) p->N_final / (float) N_init;

	for ( iteration = 1 ; iteration <= arg.itr ; iteration += 1 ) {

		double 	temp;

 if ( arg.debug ) fprintf ( stderr, " :: V( mult, p->N_final, N_init ) = %lf, %f, %f\n", mult, (float) p->N_final, (float) N_init ); fflush(stderr);
if ( arg.debug ) fprintf ( stderr, " :: mult = %f, thresh = %f, i_mult = %f, e_mult = %f\n", mult, thresh, arg.i_mult, arg.e_mult ); fflush(stderr);
		thresh *= ((arg.itr - iteration)*arg.i_mult + iteration * arg.e_mult) / arg.itr;
if ( arg.debug ) fprintf ( stderr, " :: mult = %f, thresh = %f, i_mult = %f, e_mult = %f\n", mult, thresh, arg.i_mult, arg.e_mult ); fflush(stderr);


		switch ( arg.dim ) {
			case 1:	{
				if ( arg.IST == D ) {
					fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p, s );
					reset_1D( fftw_1D_tmp, Sampling.missing, mult, TRUE, p );
					subV_1D( fftw_1D_in, fftw_1D_tmp, p );
					p->l2_of_residual_now = residual_1D( fftw_1D_tmp, p ); 
					if ( l2_test( iteration, p, "one" ) ) break;

					threshold_1D( fftw_1D_res, fftw_1D_tmp, thresh, p );
					addV_1D( fftw_1D_tmp, fftw_1D_fft, p );
				}
				if ( arg.IST == S ) {
					fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p, s );
					copy_1D( fftw_1D_tmp, fftw_1D_tmp2, p );
					replaceV_1D( fftw_1D_tmp, fftw_1D_in, Sampling.missing, 1.0, TRUE, p );
					subV_1D( fftw_1D_in, fftw_1D_tmp2, p );
					p->l2_of_residual_now = residual_1D( fftw_1D_tmp2, p );
					if ( l2_test( iteration, p, "two" ) ) break;

					fftw_1D( fftw_1D_in, fftw_1D_res, FFTW_FORWARD, p, s );
					max_level_now = find_threshold_1D( fftw_1D_res, p );
					thresh = thresh * max_level_now/max_level_before;
					max_level_before = max_level_now;
					threshold_1D( fftw_1D_res, fftw_1D_fft, thresh, p );
				}
				if ( arg.IST != D && arg.IST != S ) {
				}

			} break;
			case 2:	{
				if ( arg.IST == D ) {
					fftw_2D( fftw_2D_fft, fftw_2D_tmp, FFTW_BACKWARD, p );
					reset_2D( fftw_2D_tmp, Sampling.missing, mult, TRUE, p );
					subV_2D( fftw_2D_in, fftw_2D_tmp, p );
					p->l2_of_residual_now = residual_2D( fftw_2D_tmp, p );
					if ( l2_test( iteration, p, "three" ) ) break;
					
					fftw_2D( fftw_2D_tmp, fftw_2D_res, FFTW_FORWARD, p );
					threshold_2D( fftw_2D_res, fftw_2D_tmp, thresh, p );
					addV_2D( fftw_2D_tmp, fftw_2D_fft, p );
				}
				if ( arg.IST == S ) {
					fftw_2D( fftw_2D_fft, fftw_2D_tmp, FFTW_BACKWARD, p );
					copy_2D( fftw_2D_tmp, fftw_2D_tmp2, p );
					replaceV_2D( fftw_2D_tmp, fftw_2D_in, Sampling.missing, 1.0, TRUE, p );
					subV_2D( fftw_2D_in, fftw_2D_tmp2, p );
					p->l2_of_residual_now = residual_2D( fftw_2D_tmp2, p );
					if ( l2_test( iteration, p, "four" ) ) break;

					fftw_2D( fftw_2D_in, fftw_2D_res, FFTW_FORWARD, p );
					max_level_now = find_threshold_2D( fftw_2D_res, p );
					thresh = thresh * max_level_now/max_level_before;
					max_level_before = max_level_now;
					threshold_2D( fftw_2D_res, fftw_2D_fft, thresh, p );
				}
			} break;
			case 3:	{

				if ( arg.IST == D ) {
					fftw_3D( fftw_3D_fft, fftw_3D_tmp, FFTW_BACKWARD, p );
					reset_3D( fftw_3D_tmp, Sampling.missing, mult, TRUE, p );
					subV_3D( fftw_3D_in, fftw_3D_tmp, p );
					p->l2_of_residual_now = residual_3D( fftw_3D_tmp, p );
					if ( l2_test( iteration, p, "five" ) ) break;

					fftw_3D( fftw_3D_tmp, fftw_3D_res, FFTW_FORWARD, p );
					thresh *= arg.i_mult;
					threshold_3D( fftw_3D_res, fftw_3D_tmp, thresh, p );
					addV_3D( fftw_3D_tmp, fftw_3D_fft, p );

				}
				if ( arg.IST == S ) {
					fftw_3D( fftw_3D_fft, fftw_3D_tmp, FFTW_BACKWARD, p );
					copy_3D( fftw_3D_tmp, fftw_3D_tmp2, p );
					replaceV_3D( fftw_3D_tmp, fftw_3D_in, Sampling.missing, 1.0, TRUE, p );
					subV_3D( fftw_3D_in, fftw_3D_tmp2, p );
					p->l2_of_residual_now = residual_3D( fftw_3D_tmp2, p );
					if ( l2_test( iteration, p, "six" ) ) break;

					fftw_3D( fftw_3D_in, fftw_3D_res, FFTW_FORWARD, p );
					max_level_now = find_threshold_3D( fftw_3D_res, p );
					thresh = thresh * max_level_now/max_level_before;
					max_level_before = max_level_now;
					threshold_3D( fftw_3D_res, fftw_3D_fft, thresh, p );
				}
			} break;
			case 4:	{
				if ( arg.IST == D ) {
					fftw_4D( fftw_4D_fft, fftw_4D_tmp, FFTW_BACKWARD, p );
//if (arg.debug) fprintf ( stderr, "Sven was here 2\n");
					reset_4D( fftw_4D_tmp, Sampling.missing, mult, TRUE, p );
//if (arg.debug) fprintf ( stderr, "Sven was here 3\n");
					subV_4D( fftw_4D_in, fftw_4D_tmp, p );
//if (arg.debug) fprintf ( stderr, "Sven was here 4\n");
					p->l2_of_residual_now = residual_4D( fftw_4D_tmp, p );

if (arg.debug) {
	int	a;
	for( a = 0; a < p->T_final ; a++ ) {
		int	c = coord2( a , 0 , 0 , 0 , p );
		fprintf( stderr, "%e ; ", fftw_4D_in[c][0][0][0][0]);
	}
	fprintf( stderr, "\n");
	for( a = 0; a < p->T_final ; a++ ) {
		int	c = coord2( a , 0 , 0 , 0 , p );
		fprintf( stderr, "%e ; ", fftw_4D_fft[c][0][0][0][0]);
	}
	fprintf( stderr, "\n");
	for( a = 0; a < p->T_final ; a++ ) {
		int	c = coord2( a , 0 , 0 , 0 , p );
		fprintf( stderr, "%e ; ", fftw_4D_tmp[c][0][0][0][0]);
	}
	fprintf( stderr, "\n");
	for( a = 0; a < p->T_final ; a++ ) {
		int	c = coord2( a , 0 , 0 , 0 , p );
		fprintf( stderr, "%e ; ", fftw_4D_res[c][0][0][0][0]);
	}
	fprintf( stderr, "\n");
}

					if ( l2_test( iteration, p, "seven" ) ) break;	
//if (arg.debug) fprintf ( stderr, "Sven was here 5\n");

					fftw_4D( fftw_4D_tmp, fftw_4D_res, FFTW_FORWARD, p );
//if (arg.debug) fprintf ( stderr, "Sven was here 6\n");
					threshold_4D( fftw_4D_res, fftw_4D_tmp, thresh, p );
//if (arg.debug) fprintf ( stderr, "Sven was here 7\n");
					addV_4D( fftw_4D_tmp, fftw_4D_fft, p );
//if (arg.debug) fprintf ( stderr, "Sven was here 8\n");
				}
				if ( arg.IST == S ) {
					fftw_4D( fftw_4D_fft, fftw_4D_tmp, FFTW_BACKWARD, p );
					copy_4D( fftw_4D_tmp, fftw_4D_tmp2, p );
					replaceV_4D( fftw_4D_tmp, fftw_4D_in, Sampling.missing, 1.0, TRUE, p );
					subV_4D( fftw_4D_in, fftw_4D_tmp2, p );
					p->l2_of_residual_now = residual_4D( fftw_4D_tmp2, p );
 					if ( l2_test( iteration, p, "eight" ) ) break;
	
					fftw_4D( fftw_4D_in, fftw_4D_res, FFTW_FORWARD, p );
					max_level_now = find_threshold_4D( fftw_4D_res, p );
					thresh = thresh * max_level_now/max_level_before;
					max_level_before = max_level_now;
					threshold_4D( fftw_4D_res, fftw_4D_fft, thresh, p );
				}
			} break;

			default: {
				fprintf( stderr, "Unspecified case in main loop case statement in istLoop.c\n" );
				exit( 1 );
			} break;

		}

//		fprintf( stderr, "Sven was here 0.5\n" );

		if ( l2r_fp ) fprintf( l2r_fp ,
			"set no = %0d/%0d, IST iteration = %d,  l2 of residual past = %le , l2 of residual now = %le\n", 
			N, N_iter, iteration, p->l2_of_residual_past, p->l2_of_residual_now ); fflush( l2r_fp );

//if ( arg.debug ) fprintf( stderr, "End istLoop iteration = %d arg.itr = %d\n", iteration, arg.itr);
//if ( arg.debug ) fprintf( stderr, "l2_of_residual_past = %f l2_of_residual_now = %f\n", p->l2_of_residual_past, p->l2_of_residual_now );
		if ( l2_test( iteration, p, "nine" ) ) break;

		p->l2_of_residual_past = p->l2_of_residual_now;
//if ( arg.debug ) fprintf( stderr, "Bottom istLoop\n");
	}

//if ( arg.debug ) fprintf( stderr, "At istLoop finalize\n");

	switch ( arg.dim ) {
		case 1: {
			if ( arg.IST == D ) {
				fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p, s );
	int x;
	for ( x = 0 ; x < p->X_final ; x++ ) {
		fprintf( stderr,"fftw_1D backward %le\n", fftw_1D_tmp[x][0] );
	}
				reset_1D( fftw_1D_tmp, Sampling.missing, mult, TRUE, p );
				subV_1D( fftw_1D_in, fftw_1D_tmp, p );
				copy_1D( fftw_1D_tmp, fftw_1D_in, p );
				fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p, s );
	for ( x = 0 ; x < p->X_final ; x++ ) {
		fprintf( stderr,"fftw_1D forward %le\n", fftw_1D_tmp[x][0] );
	}
				reset_1D( fftw_1D_tmp, *All, mult, TRUE, p );
	for ( x = 0 ; x < p->X_final ; x++ ) {
		fprintf( stderr,"outLoop: %le\n", fftw_1D_tmp[x][0] );
	}
			}
			if ( arg.IST == S ) {
				fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p, s );
				copy_1D( fftw_1D_tmp2, fftw_1D_in, p );
			}
		} break;
		case 2: {
			if ( arg.IST == D ) {
				fftw_2D( fftw_2D_fft, fftw_2D_tmp, FFTW_BACKWARD, p );
				reset_2D( fftw_2D_tmp, Sampling.missing, mult, TRUE, p );
				subV_2D( fftw_2D_in, fftw_2D_tmp, p );
				copy_2D( fftw_2D_tmp, fftw_2D_in, p );
				fftw_2D( fftw_2D_fft, fftw_2D_tmp, FFTW_BACKWARD, p );
				reset_2D( fftw_2D_tmp, *All, mult, TRUE, p );
			}
			if ( arg.IST == S ) {
				fftw_2D( fftw_2D_fft, fftw_2D_tmp, FFTW_BACKWARD, p );
				copy_2D( fftw_2D_tmp2, fftw_2D_in, p );
			}
		} break;
		case 3: {
			if ( arg.IST == D ) {
				fftw_3D( fftw_3D_fft, fftw_3D_tmp, FFTW_BACKWARD, p );
				reset_3D( fftw_3D_tmp, Sampling.missing, mult, TRUE, p );
				subV_3D( fftw_3D_in, fftw_3D_tmp, p );
				copy_3D( fftw_3D_tmp, fftw_3D_in, p );
				fftw_3D( fftw_3D_fft, fftw_3D_tmp, FFTW_BACKWARD, p );
				reset_3D( fftw_3D_tmp, *All, mult, TRUE, p );
			}
			if ( arg.IST == S ) {
				fftw_3D( fftw_3D_fft, fftw_3D_tmp, FFTW_BACKWARD, p );
				copy_3D( fftw_3D_tmp2, fftw_3D_in, p );
			}
		} break;
		case 4: {
			if ( arg.IST == D ) {
				fftw_4D( fftw_4D_fft, fftw_4D_tmp, FFTW_BACKWARD, p );
				reset_4D( fftw_4D_tmp, Sampling.missing, mult, TRUE, p );
				subV_4D( fftw_4D_in, fftw_4D_tmp, p );
				copy_4D( fftw_4D_tmp, fftw_4D_in, p );
				fftw_4D( fftw_4D_fft, fftw_4D_tmp, FFTW_BACKWARD, p );
				reset_4D( fftw_4D_tmp, *All, mult, TRUE, p );
			}
			if ( arg.IST == S ) {
				fftw_4D( fftw_4D_fft, fftw_4D_tmp, FFTW_BACKWARD, p );
				copy_4D( fftw_4D_tmp2, fftw_4D_in, p );
			}
		} break;
		default: {
			fprintf( stderr, "Unspecified case in exit loop case statement in istLoop.c\n" );
			exit( 1 );
		} break;
	}

//if ( arg.debug ) fprintf( stderr, "At istLoop exit\n");

	if ( arg.verb ) fprintf( stderr, "set no = %0d/%0d, done %d IST iterations\n", N+1, N_iter, iteration ); fflush( NULL );
}
