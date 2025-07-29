#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "util.h"
#include "args.h"
#include "args_PGSselect.h"
#include "OneDtable.h"
#include "TwoDtable.h"
#include "poisson.h"


int	main( int argc, char* *argv )
{

	arg_t	arg;

	FILE	*out_fp = stdout;
	int	i, k, d;

	int vector_size = 128;
       	int vector_size_BB = 128;
       	int add_size = 128; 

	string  *key = NULL;

	int *PGS2_best_seed = NULL; float *PGS2_best_value = NULL;
	int *PGS2_worst_seed = NULL; float *PGS2_worst_value = NULL;
	int *PGS1_best_seed = NULL; float *PGS1_best_value = NULL;
	int *PGS1_worst_seed = NULL; float *PGS1_worst_value = NULL;
       	int length = 0;

	string  *key_BB = NULL;

	int *PGS2_best_seed_BB = NULL; float *PGS2_best_value_BB = NULL;
	int *PGS2_worst_seed_BB = NULL; float *PGS2_worst_value_BB = NULL;
	int length_BB = 0;


	arg_init( &arg );

	arg_scan( &arg, argc, argv );

	if ( strcmp( arg.out_name, "" ) ) {
		if ( (out_fp = fopen( arg.out_name, "w")) == NULL ) {
			fprintf( stderr, "Cannot find file %s!\n", arg.out_name );
			exit( 1 );
		}
	}


	

	if ( arg.dim == 1 ) 
	{
	       	key = (string*) malloc(vector_size * sizeof(string) );
	       	PGS2_best_seed = (int*) malloc(vector_size * sizeof(int) );
	       	PGS2_best_value = (float*) malloc(vector_size * sizeof(float) );
	       	PGS2_worst_seed = (int*) malloc(vector_size * sizeof(int) );
	       	PGS2_worst_value = (float*) malloc(vector_size * sizeof(float) );
	       	PGS1_best_seed = (int*) malloc(vector_size * sizeof(int) );
	       	PGS1_best_value = (float*) malloc(vector_size * sizeof(float) );
	       	PGS1_worst_seed = (int*) malloc(vector_size * sizeof(int) );
		PGS1_worst_value = (float*) malloc(vector_size * sizeof(float) );

		(void) init1d( &key,
			&PGS2_best_seed,  &PGS2_best_value,
			&PGS2_worst_seed, &PGS2_worst_value,
			&PGS1_best_seed,  &PGS1_best_value,
			&PGS1_worst_seed, &PGS1_worst_value,
			vector_size, add_size, &length
	      	);
		
		if ( arg.list ) {
			for ( i = 0 ; i < length; i+= 1 ) 
			fprintf( stderr, "%4d: %-12s %4d %7.2e %4d %7.2e %4d %7.2e %4d %7.2e \n",
				i+1, (key)[i],
			       	(PGS2_best_seed)[i], (PGS2_best_value)[i],
			       	(PGS2_worst_seed)[i], (PGS2_worst_value)[i],
			       	(PGS1_best_seed)[i], (PGS1_best_value)[i],
			       	(PGS1_worst_seed)[i], (PGS1_worst_value)[i]
				);
		}

	} else if ( arg.dim == 2 )
	{
	       	key_BB = (string*) malloc(vector_size_BB * sizeof(string) );
	       	PGS2_best_seed_BB = (int*) malloc(vector_size_BB * sizeof(int) );
	       	PGS2_best_value_BB = (float*) malloc(vector_size_BB * sizeof(float) );
	       	PGS2_worst_seed_BB = (int*) malloc(vector_size_BB * sizeof(int) );
	       	PGS2_worst_value_BB = (float*) malloc(vector_size_BB * sizeof(float) );

		(void) init2d( &key_BB, &PGS2_best_seed_BB, &PGS2_best_value_BB,
			&PGS2_worst_seed_BB, &PGS2_worst_value_BB,
			vector_size_BB,
			add_size, &length_BB
	      	);

		if ( arg.list ) {
			for ( i = 0 ; i < length_BB; i+= 1 )
			fprintf( stderr, "%4d: %-14s %4d %7.2e %4d %7.2e \n",
				i+1, (key_BB)[i],
			       	(PGS2_best_seed_BB)[i], (PGS2_best_value_BB)[i],
			       	(PGS2_worst_seed_BB)[i], (PGS2_worst_value_BB)[i]
				);
		}
	};
	
	if( argc < 2)
	{
		fprintf(stderr, "usage %s -list 1 / -sampling <sample_size>of<total_size> \n", argv[0]  );
		exit( 1 );
	}

	for ( d = 1; d <= arg.dim; d++ ) {
		if ( d == 1 && arg.dim == 2 ) {
			key = key_BB;
			PGS2_best_seed = PGS2_best_seed_BB;	
			PGS2_best_value = PGS2_best_value_BB;	
			PGS2_worst_seed = PGS2_worst_seed_BB;	
			PGS2_worst_value = PGS2_worst_value_BB;	
			length = length_BB;
		}
		
			
		for ( i = 0 ; i < length; i+= 1 ) {

			if ( !strcmp( key[i], arg.sampling ) ) {

			string	sampled;
			string	full_X;
			string	full_XY;
			char*	tmp;
			char*	tmp2;
			char**	arguments = NULL;


	       		arguments = (char**) malloc(10 * sizeof(char**) );
			for ( k = 0 ; k < 10 ; k+= 1 )
			{
	       			arguments[k] = (char*) malloc(32 * sizeof(char*) );
			}

			if ( arg.dim == 1 ) 
			{
				fprintf(stderr, "%s\t%d\t%e\t%d\t%e\t%d\t%e\t%d\t%e\n",
					key[i],
					PGS2_best_seed[i], PGS2_best_value[i],
					PGS2_worst_seed[i], PGS2_worst_value[i],
					PGS1_best_seed[i], PGS1_best_value[i],
					PGS1_worst_seed[i], PGS1_worst_value[i]
				      );

				strcpy( sampled, key[i]);
			        tmp = index( sampled, 'o');
				*tmp = '\0';


				strcpy( full_X, key[i]);
			        tmp = index( full_X, 'o');

				strcpy( arguments[0], "./poisson3" );
				strcpy( arguments[1], "1" );

				if ( arg.worst == 0 )
				{

					if ( arg.PGS1only ) {
						fprintf( stderr, "Selecting PGS1 best sampling only\n");
						sprintf( arguments[2], "%d", PGS1_best_seed[i] );
						strcpy( arguments[3], "1" );
					} else
					if ( arg.PGS2only ) {
						fprintf( stderr, "Selecting PGS2 best sampling only\n");
						sprintf( arguments[2], "%d", PGS2_best_seed[i] );
						strcpy( arguments[3], "2" );
					} else {
	
						if ( PGS1_best_value[i] > PGS2_best_value[i] ) {
							fprintf( stderr, "Selecting PGS1 best sampling\n");
							sprintf( arguments[2], "%d", PGS1_best_seed[i] );
							strcpy( arguments[3], "1" );
						} else {
							fprintf( stderr, "Selecting PGS2 best sampling\n");
							sprintf( arguments[2], "%d", PGS2_best_seed[i] );
							strcpy( arguments[3], "2" );
						}
					}
				} else
				{
					if ( arg.PGS1only ) {
						fprintf( stderr, "Selecting PGS1 worst sampling only\n");
						sprintf( arguments[2], "%d", PGS1_worst_seed[i] );
						strcpy( arguments[3], "1" );
					} else
					if ( arg.PGS2only ) {
							fprintf( stderr, "Selecting PGS2 worst sampling only\n");
							sprintf( arguments[2], "%d", PGS2_worst_seed[i] );
							strcpy( arguments[3], "2" );
					} else {
			
						if ( PGS1_worst_value[i] < PGS2_worst_value[i] ) {
							fprintf( stderr, "Selecting PGS1 worst sampling\n");
							sprintf( arguments[2], "%d", PGS1_worst_seed[i] );
							strcpy( arguments[3], "1" );
						} else
						{
							fprintf( stderr, "Selecting PGS2 worst sampling\n");
							sprintf( arguments[2], "%d", PGS2_worst_seed[i] );
							strcpy( arguments[3], "2" );
						}
					}
				}

				strcpy( arguments[4], sampled );
				strcpy( arguments[5], "0.00001" );
				strcpy( arguments[6], tmp+2 );

				strcpy( arguments[7], "0" );
				strcpy( arguments[8], "0" );
				strcpy( arguments[9], "0" );

				main_poisson( 10, arguments, out_fp ); 
				break;
			}
			if ( arg.dim == 2 ) 
			{

				fprintf(stderr,
					"%s\t%d\t%e\t%d\t%e\n",
					key[i],
					PGS2_best_seed[i], PGS2_best_value[i],
					PGS2_worst_seed[i], PGS2_worst_value[i]
				      );
			

				strcpy( sampled, key[i]);
	
				tmp = index( sampled, 'o');
				*tmp = '\0';


				strcpy( full_XY, key[i]);
		        	tmp = index( full_XY, 'o');
	
				strcpy( full_X, tmp+2 );
				tmp2 = index( full_X, 'x');
				*tmp2 = '\0';


				strcpy( arguments[0], "./poisson3" );
				strcpy( arguments[1], "2" );
				sprintf( arguments[2], "%d", PGS2_best_seed[i] );
				strcpy( arguments[3], "2" );
				strcpy( arguments[4], sampled );
				strcpy( arguments[5], "0.00001" );
				strcpy( arguments[6], full_X );
				strcpy( arguments[7], tmp2+1 );
				strcpy( arguments[8], "0" );
				strcpy( arguments[9], "0" );
	  
					main_poisson( 10, arguments, out_fp ); 
					break;
				}

			};
		};

		if ( i == length ) 
		{
			fprintf( stderr, "%s not in the table\n", arg.sampling );
		}

		exit( 0 );
	};

}


