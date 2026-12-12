
#if !defined(KRATOS_GID_INPUT)
#define KRATOS_GID_INPUT

#include "../includes/input_c_parser.h"
#include "../includes/input.h"

namespace Kratos
{
    class GidInput : public Input
    {
      public:
    
        typedef std::shared_ptr<GidInput> Pointer;
        
        GidInput( const String& InputFileName ) : Input( InputFileName )
        {
        }
        
        virtual ~GidInput()
        {
        }
        
        void Read( Kernel* pKernel )
        {
            InputCParser parser( pKernel, mpInputFile, 0 );

            // Name the file and the line on every error raised while this file is read or while one of its statements
            // runs (statements run as they are parsed, so a file read by a statement adds its own file and line first).
            // The line is that of the innermost statement that stopped ( its last token: its ';', or the '}' of a block or
            // for loop ), also inside { } blocks and for loops; for a parse error, the token the parser stopped at
            // ( InputCParser::ErrorLine ).
            // Out of memory is passed on unchanged: Kernel::Execute reports it apart.
            try
            {
                parser.yyparse();
            }
            catch( std::bad_alloc& )
            {
                throw;
            }
            catch( std::exception& e )
            {
                String buffer;
                buffer << e.what() << "\n    in input file " << mFileName << ", line " << parser.ErrorLine();
                throw std::runtime_error( buffer );
            }
            catch( ... )
            {
                String buffer;
                buffer << "unknown exception\n    in input file " << mFileName << ", line " << parser.ErrorLine();
                throw std::runtime_error( buffer );
            }
        } 
    }; 
} 

#endif 

