#ifndef	 _readpipe_H
#define	 _readpipe_H	1
void     readreal( FILE* in_fp, float* stream_r, int N );

void	readfile( FILE* in_fp, float* stream_r, float* stream_i, int N );

void     readPipe( FILE *in_fp, void* data_in, param_t* Param, arg_t arg );

#endif	 /* _readpipe_H */
