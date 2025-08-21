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

	double	thresh = 0.0;

	int	i = 0;
	int	iteration;

	double	max_level_before = 0.0;
	double	max_level_now = 0.0;

	FILE*	tmp_fp;
	
	
	p->l2_of_residual_past = 0.0;

if ( arg.debug ) fprintf( stderr, "At istLoop init; arg.dim = %d\n", arg.dim);

	switch ( arg.dim ) {
		double 	temp;
		case 1:	{

			fftw_1D_in = (fftw_complex*) fftw_mats[0];
			fftw_1D_fft = (fftw_complex*) fftw_mats[1];
			fftw_1D_tmp = (fftw_complex*) fftw_mats[2];
			fftw_1D_res = (fftw_complex*) fftw_mats[3];
			fftw_1D_tmp2 = (fftw_complex*) fftw_mats[4];

			fftw_1D( fftw_1D_in, fftw_1D_res, FFTW_FORWARD, p );
			thresh = find_threshold_1D( fftw_1D_res, p );
			max_level_before = thresh; thresh *= arg.i_mult;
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
			max_level_before = thresh; thresh *= arg.i_mult;
			threshold_2D( fftw_2D_res, fftw_2D_fft, thresh, p );
		} break;
		case 3:	{
			fftw_3D_in = (fftw_oct*) fftw_mats[0];
			fftw_3D_fft = (fftw_oct*) fftw_mats[1];
			fftw_3D_tmp = (fftw_oct*) fftw_mats[2];
			fftw_3D_res = (fftw_oct*) fftw_mats[3];
			fftw_3D_tmp2 = (fftw_oct*) fftw_mats[4];

			if (arg.debug) fprintf( stderr, "case 3.0\n");

if ( arg.debug) fprintf ( stderr, " :: V( fftw_3D_in ) = %lf\n",  residual_3D( fftw_3D_in, p ) );
			fftw_3D( fftw_3D_in, fftw_3D_res, FFTW_FORWARD, p ); 
if ( arg.debug) fprintf ( stderr, " :: V( fftw_3D_res ) = %lf\n",  residual_3D( fftw_3D_res, p ) );
			thresh = find_threshold_3D( fftw_3D_in , p ); 
if ( arg.debug) fprintf ( stderr, " :: V( fftw_3D_res ) = %lf\n",  residual_3D( fftw_3D_res, p ) );
if ( arg.debug) fprintf ( stderr, "maxlevel before = %lf, ", thresh );
			thresh *= arg.i_mult;
if ( arg.debug) fprintf ( stderr, "maxlevel before = %lf, ", thresh );
			thresh *= arg.i_mult;
if ( arg.debug) fprintf ( stderr, "thresh = %lf, %lf\n", thresh, arg.i_mult );
if ( arg.debug) fprintf ( stderr, " :: V ( thresh = %lf, %lf\n", thresh, arg.i_mult );

			threshold_3D( fftw_3D_res, fftw_3D_fft, thresh, p ); 
if ( arg.debug) fprintf ( stderr, " :: V( fftw_3D_fft ) = %lf\n",  residual_3D( fftw_3D_fft, p ) );
		} break;
		case 4:	{
			fftw_4D_in = (fftw_hex*) fftw_mats[0];
			fftw_4D_fft = (fftw_hex*) fftw_mats[1];
			fftw_4D_tmp = (fftw_hex*) fftw_mats[2];
			fftw_4D_res = (fftw_hex*) fftw_mats[3];
			fftw_4D_tmp2 = (fftw_hex*) fftw_mats[4];

			fftw_4D( fftw_4D_in, fftw_4D_res, FFTW_FORWARD, p );
			thresh = find_threshold_4D( fftw_4D_res, p ); thresh *= arg.i_mult;
			max_level_before = thresh; thresh *= arg.i_mult;
			threshold_4D( fftw_4D_res, fftw_4D_fft, thresh, p );
		} break;
		default: {
			fprintf( stderr, "Unspecified case in init loop case statement in istLoop.c\n" );
			exit( 1 );
		} break;
	}
if (arg.debug) fprintf ( stderr, "Sven was here 0\n");

	double	mult = p->N_final / N_init;

	for ( iteration = 1 ; iteration <= arg.itr ; iteration += 1 ) {

if ( arg.debug ) fprintf( stderr, "At istLoop iteration = %d arg.itr = %d\n", iteration, arg.itr);

		double 	temp;

if ( arg.debug ) fprintf ( stderr, " :: V( mult ) = %lf\n", mult ); fflush(stderr);
if ( arg.debug ) fprintf ( stderr, " :: mult = %f, thresh = %f, i_mult = %f, e_mult = %f\n", mult, thresh, arg.i_mult, arg.e_mult ); fflush(stderr);
		thresh *= ((arg.itr - iteration)*arg.i_mult + iteration * arg.e_mult) / arg.itr;
if ( arg.debug ) fprintf ( stderr, " :: mult = %f, thresh = %f, i_mult = %f, e_mult = %f\n", mult, thresh, arg.i_mult, arg.e_mult ); fflush(stderr);


// if (arg.debug) fprintf ( stderr, " :: V( fftw_1D_tmp2 ) = %lf\n",  residual_1D( fftw_1D_tmp2, p ) );
		switch ( arg.dim ) {
			case 1:	{
if (arg.debug) fprintf ( stderr, " :: V( fftw_1D_in ) = %lf\n",  residual_1D( fftw_1D_in, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_1D_fft ) = %lf\n",  residual_1D( fftw_1D_fft, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_1D_tmp ) = %lf\n",  residual_1D( fftw_1D_tmp, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_1D_res ) = %lf\n",  residual_1D( fftw_1D_res, p ) );
fflush( stderr );
if (arg.debug) fprintf ( stderr, "Sven was here 1\n");
if (arg.debug) fprintf ( stderr, "case 1\n");
				if ( arg.IST == D ) {
if (arg.debug) fprintf ( stderr, "arg.IST == D\n" );					
					fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p );
					reset_1D( fftw_1D_tmp, Sampling.missing, mult, TRUE, p );
					subV_1D( fftw_1D_in, fftw_1D_tmp, p );
					p->l2_of_residual_now = residual_1D( fftw_1D_tmp, p ); 
					if ( l2_test( iteration, p, "one" ) ) break;

					fftw_1D( fftw_1D_tmp, fftw_1D_res, FFTW_FORWARD, p );
					threshold_1D( fftw_1D_res, fftw_1D_tmp, thresh, p );
					addV_1D( fftw_1D_tmp, fftw_1D_fft, p );
				}
				if ( arg.IST == S ) {
if (arg.debug) fprintf ( stderr, "arg.IST == S\n" );					
					fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p );
					copy_1D( fftw_1D_tmp, fftw_1D_tmp2, p );
					replaceV_1D( fftw_1D_tmp, fftw_1D_in, Sampling.missing, 1.0, TRUE, p );
					subV_1D( fftw_1D_in, fftw_1D_tmp2, p );
					p->l2_of_residual_now = residual_1D( fftw_1D_tmp2, p );
					if ( l2_test( iteration, p, "two" ) ) break;

					fftw_1D( fftw_1D_in, fftw_1D_res, FFTW_FORWARD, p );
					max_level_now = find_threshold_1D( fftw_1D_res, p );
					thresh = thresh * max_level_now/max_level_before;
					max_level_before = max_level_now;
					threshold_1D( fftw_1D_res, fftw_1D_fft, thresh, p );
				}
				if ( arg.IST != D && arg.IST != S ) {
if (arg.debug) fprintf ( stderr, "arg.IST == ?\n" );					
				}

			} break;
			case 2:	{
if (arg.debug) fprintf ( stderr, " :: V( fftw_2D_in ) = %lf\n",  residual_2D( fftw_2D_in, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_2D_fft ) = %lf\n",  residual_2D( fftw_2D_fft, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_2D_tmp ) = %lf\n",  residual_2D( fftw_2D_tmp, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_2D_res ) = %lf\n",  residual_2D( fftw_2D_res, p ) );
fflush( stderr );
if (arg.debug) fprintf ( stderr, "Sven was here 1\n");
				if ( arg.IST == D ) {
					fftw_2D( fftw_2D_fft, fftw_2D_tmp, FFTW_BACKWARD, p );
					reset_2D( fftw_2D_tmp, Sampling.missing, mult, TRUE, p );
					subV_2D( fftw_2D_in, fftw_2D_tmp, p );
					p->l2_of_residual_now = residual_2D( fftw_2D_tmp, p );
					//fprintf( stderr, "Here!\n");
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
if (arg.debug) fprintf ( stderr, " :: V( fftw_3D_in ) = %lf\n",  residual_3D( fftw_3D_in, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_3D_fft ) = %lf\n",  residual_3D( fftw_3D_fft, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_3D_tmp ) = %lf\n",  residual_3D( fftw_3D_tmp, p ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_3D_res ) = %lf\n",  residual_3D( fftw_3D_res, p ) );
fflush( stderr );
if (arg.debug) fprintf ( stderr, "Sven was here 1\n");
				if ( arg.IST == D ) {
					fftw_3D( fftw_3D_fft, fftw_3D_tmp, FFTW_BACKWARD, p );
//		fprintf ( stderr, " :: V( fftw_3D_tmp ) = %lf\n", residual_3D( fftw_3D_tmp, p ) );
					reset_3D( fftw_3D_tmp, Sampling.missing, mult, TRUE, p );
		//fprintf ( stderr, " :: V( fftw_3D_tmp ) = %lf\n", residual_3D( fftw_3D_tmp, p ) );
					subV_3D( fftw_3D_in, fftw_3D_tmp, p );
		//fprintf ( stderr, " :: V( fftw_3D_tmp ) = %lf\n", residual_3D( fftw_3D_tmp, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_in ) = %lf\n", residual_3D( fftw_3D_in, p ) );
					p->l2_of_residual_now = residual_3D( fftw_3D_tmp, p );
		//fprintf ( stderr, " :: V( fftw_3D_tmp ) = %lf\n", p->l2_of_residual_now );
//					if ( l2_test( iteration, p, "five" ) ) break;

		//fprintf ( stderr, " :: V( forwardIST )\n" );
		//fprintf ( stderr, " :: V( fftw_3D_fft before forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_fft, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_res before forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_res, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_tmp before forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_tmp, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_in before forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_in, p ) );

					fftw_3D( fftw_3D_tmp, fftw_3D_res, FFTW_FORWARD, p );


		//fprintf ( stderr, " :: V( fftw_3D_res forward ) = %lf\n", residual_3D( fftw_3D_res, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_tmp forward ) = %lf\n", residual_3D( fftw_3D_tmp, p ) );
		//fprintf ( stderr, " :: V ( maxlevel before ) = %lf, ", thresh );
					thresh *= arg.i_mult;
		//fprintf ( stderr, "thresh = %lf, %lf\n", thresh, arg.i_mult );
	//fprintf ( stderr, " :: V ( thresh = %lf, %lf\n", thresh, arg.i_mult );

					threshold_3D( fftw_3D_res, fftw_3D_tmp, thresh, p );
		//fprintf ( stderr, " :: V( fftw_3D_res forward ) = %lf\n", residual_3D( fftw_3D_res, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_tmp forward ) = %lf\n", residual_3D( fftw_3D_tmp, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_fft forward ) = %lf\n", residual_3D( fftw_3D_fft, p ) );
					addV_3D( fftw_3D_tmp, fftw_3D_fft, p );

		//fprintf ( stderr, " :: V( fftw_3D_fft after forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_fft, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_res after forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_res, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_tmp after forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_tmp, p ) );
		//fprintf ( stderr, " :: V( fftw_3D_in after forwardIST FFT ) = %lf\n", residual_3D( fftw_3D_in, p ) );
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
					reset_4D( fftw_4D_tmp, Sampling.missing, mult, TRUE, p );
					subV_4D( fftw_4D_in, fftw_4D_tmp, p );
					p->l2_of_residual_now = residual_4D( fftw_4D_tmp, p );
					if ( l2_test( iteration, p, "seven" ) ) break;	

					fftw_4D( fftw_4D_tmp, fftw_4D_res, FFTW_FORWARD, p );
					threshold_4D( fftw_4D_res, fftw_4D_tmp, thresh, p );
					addV_4D( fftw_4D_tmp, fftw_4D_fft, p );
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

		if ( l2r_fp ) fprintf( l2r_fp ,
			"set no = %0d/%0d, IST iteration = %d,  l2 of residual past = %le , l2 of residual now = %le\n", 
			N, N_iter, iteration, p->l2_of_residual_past, p->l2_of_residual_now ); fflush( l2r_fp );

if ( arg.debug ) fprintf( stderr, "End istLoop iteration = %d arg.itr = %d\n", iteration, arg.itr);
if ( arg.debug ) fprintf( stderr, "l2_of_residual_past = %f l2_of_residual_now = %f\n", p->l2_of_residual_past, p->l2_of_residual_now );
		if ( l2_test( iteration, p, "nine" ) ) break;

		p->l2_of_residual_past = p->l2_of_residual_now;
if ( arg.debug ) fprintf( stderr, "Bottom istLoop\n");
	}

if ( arg.debug ) fprintf( stderr, "At istLoop finalize\n");

	switch ( arg.dim ) {
		case 1: {
			if ( arg.IST == D ) {
				fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p );
				reset_1D( fftw_1D_tmp, Sampling.missing, mult, TRUE, p );
				subV_1D( fftw_1D_in, fftw_1D_tmp, p );
				copy_1D( fftw_1D_tmp, fftw_1D_in, p );
				fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p );
				reset_1D( fftw_1D_tmp, *All, mult, TRUE, p );
			}
			if ( arg.IST == S ) {
				fftw_1D( fftw_1D_fft, fftw_1D_tmp, FFTW_BACKWARD, p );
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

if ( arg.debug ) fprintf( stderr, "At istLoop exit\n");

	if ( arg.verb ) fprintf( stderr, "set no = %0d/%0d, done %d IST iterations\n", N+1, N_iter, iteration ); fflush( NULL );
}
