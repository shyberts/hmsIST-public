#include "util.h"

#include <signal.h>

#include "args.h"
#include "args_ist.h"
#include "fft.h"
#include "readheader.h"
#include "readphf.h"
#include "readpipe.h"
#include "sampling.h"
#include "writephf.h"
#include "readpipe.h"
#include "writepipe.h"
#include "read_directpipe.h"
#include "bruker.h"

#define TRUE 1
#define FALSE 0

int	main( int argc, char** argv)
{
	fftw_complex	 *fftw_in, *fftw_fft, *fftw_tmp, *fftw_res, *fftw_tmp2;
	fftw_quart	 *fftw_2D_in, *fftw_2D_fft, *fftw_2D_tmp, *fftw_2D_res, *fftw_2D_tmp2;
	fftw_oct	 *fftw_3D_in, *fftw_3D_fft, *fftw_3D_tmp, *fftw_3D_res, *fftw_3D_tmp2;
	fftw_hex	 *fftw_4D_in, *fftw_4D_fft, *fftw_4D_tmp, *fftw_4D_res, *fftw_4D_tmp2;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;
	FILE		*res_fp = NULL;
	FILE		*l2r_fp = NULL;

	double		thresh = 0;
	float		fdata[512];

	param_t		*Param;
	arg_t		arg;

	sampling_t	Sampling;
	ivect_t		All;

	int		N, N_iter = 0;
	int		N_init = 0;
	int		i = 0, k = 0;


	Param = (param_t*) malloc( sizeof( param_t ) );

	arg.intZF = 1;
	arg.dim = 1;

	Param->X_final = 16;
	Param->twoX_final = 16;

	for ( i = 1 ; i <= arg.intZF ; i++ ) {
		Param->twoX_final *= 2;
	}

	Param->N_final = Param->X_final;
	Param->ft_end = Param->twoX_final;

	fftw_in  = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
	fftw_fft = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
	fftw_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
	fftw_res = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );

	for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_in[i], 0.0 );

	for ( i = 0 ; i < Param->X_final ; i++ ) {
		double c = 2*3.14159535 * i / Param->X_final;

		fprintf( stderr, "\n[%02d]", i );
		for ( k = 0 ; k < Param->X_final ; k++ ) {
			double ck = c*k;

			fftw_in[k][0] = sin( ck ); 
			fftw_in[k][1] = -cos( ck ); 

			fprintf( stderr, " (%+05.2f,%+05.2f)", fftw_in[k][0], fftw_in[k][1] );
		}
		fprintf( stderr, "\n" );

		fft_execute_fix( fftw_in, fftw_fft, 3, FFTW_FORWARD, Param->X_final );

		fprintf( stderr, "\n[%02d] (%+05.2f,%+05.2f)\n", 3, fftw_fft[0][0], fftw_fft[0][1] );

		fft_execute_fix( fftw_fft, fftw_res, 3, FFTW_BACKWARD, Param->X_final );
		
		fprintf( stderr, "\n[%02d]", i );
		for ( k = 0 ; k < Param->X_final ; k++ ) {
			double ck = c*k;

			fprintf( stderr, " (%+05.2f,%+05.2f)", fftw_res[k][0], fftw_res[k][1] );
		}
		fprintf( stderr, "\n\n" );

	}
}
