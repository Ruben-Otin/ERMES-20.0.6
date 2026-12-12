#ifndef ERMES_INPUT_CHECK_H
#define ERMES_INPUT_CHECK_H

//***************************************************************************************************************************
//* - Checked reading of the input files that are read by position ( -12 cold plasma, -13 plane waves, -17 complex
//*   frequency ). A missing file, a value that is not a number, a missing value or a value too many stops the run with
//*   an error that names the file and the line ( Kernel::Execute prints it and exits with status 1 ). The lines are
//*   counted while the file is read ( std::getline ), so they are right for LF and CRLF files alike.
//***************************************************************************************************************************

#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

namespace ErmesInput
{
    struct Number
    {
        double value;
        int    line;
    };

    inline std::string Where( const std::string& FileName, int Line )
    {
        std::ostringstream s;
        s << FileName;
        if( Line > 0 ) s << ", line " << Line;
        return s.str();
    }

    // Every whitespace-separated token of a file that holds numbers only, with its line
    inline std::vector< Number > Read_Numbers( const std::string& FileName )
    {
        std::ifstream f( FileName );
        if( !f.is_open() ) throw std::invalid_argument( "error opening data file: " + FileName );

        std::vector< Number > numbers;
        std::string text;
        int line = 0;
        while( std::getline( f, text ) )
        {
            line++;
            std::istringstream tokens( text );
            std::string token;
            while( tokens >> token )
            {
                char* end = 0;
                double value = std::strtod( token.c_str(), &end );
                if( end == token.c_str() || *end != '\0' || !std::isfinite( value ) )
                {
                    throw std::invalid_argument( Where( FileName, line ) + ": '" + token + "' is not a number" );
                }
                numbers.push_back( Number{ value, line } );
            }
        }
        return numbers;
    }

    // Reads a file whose values are read by position ( the -12 cold plasma file ), token by token, counting the lines as it
    // reads ( so the line in a message is right whatever the line endings, LF or CRLF ).
    class Reader
    {
      public:

        explicit Reader( const std::string& FileName ) : mFileName( FileName ), mLine( 0 ), mPos( 0 )
        {
            std::ifstream f( FileName );
            if( !f.is_open() ) throw std::invalid_argument( "error opening data file: " + FileName );
            std::string text;
            while( std::getline( f, text ) ) mLines.push_back( text );
        }

        const std::string& File_Name() const { return mFileName; }

        // Line ( 1-based ) of the next token, after At_End()
        int Line() const { return int( mLine ) + 1; }

        // Skip blanks and line ends; true if nothing but blanks is left
        bool At_End()
        {
            while( mLine < mLines.size() )
            {
                const std::string& s = mLines[ mLine ];
                while( mPos < s.size() && Is_Blank( s[ mPos ] ) ) mPos++;
                if( mPos < s.size() ) return false;
                mLine++;
                mPos = 0;
            }
            return true;
        }

        // Read the named value as one whole whitespace-separated token. Stop if it is missing, or if the token is not a number of
        // the value's type: an integer field given "0.0" ( a >> read takes the "0" and leaves ".0" for the next value, so a
        // missing line shifted every later value by one ), or a real field given "1.0x".
        template< class T >
        void Read_Value( const char* Name, T& rValue )
        {
            if( At_End() ) throw std::invalid_argument( mFileName + ", end of file: the value of " + Name + " is missing" );

            const int         line  = Line();
            const std::string token = Next_Token();

            const char* s   = token.c_str();
            char*       end = 0;
            bool        ok  = false;

            if( std::is_integral< T >::value )
            {
                errno = 0;
                long value = std::strtol( s, &end, 10 );
                ok = ( end != s ) && ( *end == '\0' ) && ( errno == 0 ) &&
                     ( value >= long( std::numeric_limits< T >::min() ) ) && ( value <= long( std::numeric_limits< T >::max() ) );
                if( ok ) rValue = static_cast< T >( value );
            }
            else
            {
                double value = std::strtod( s, &end );
                ok = ( end != s ) && ( *end == '\0' ) && std::isfinite( value );
                if( ok ) rValue = static_cast< T >( value );
            }

            if( !ok )
            {
                throw std::invalid_argument( Where( mFileName, line ) + ": the value of " + Name + " is not " +
                                             ( std::is_integral< T >::value ? "an integer" : "a number" ) + " ( '" + token + "' )" );
            }
        }

        // Stop if anything but blanks is left on the current line, naming that line ( a value too many before a line read whole )
        void Expect_Line_End( const char* After )
        {
            if( mLine >= mLines.size() ) return;
            const std::string& s = mLines[ mLine ];
            std::size_t b = s.find_first_not_of( " \t\r", mPos );
            if( b == std::string::npos ) return;
            std::size_t e = s.find_last_not_of( " \t\r" );
            throw std::invalid_argument( Where( mFileName, Line() ) + ": '" + s.substr( b, e - b + 1 ) + "' found after " + After +
                                         " ( a value too many? the file paths that follow start on their own lines )" );
        }

        // The rest of the current line if it is not blank, else the next line that is not blank, without leading and trailing
        // blanks ( a file path, which may hold spaces ). Stop at the end of the file.
        std::string Read_Line( const char* Name )
        {
            while( mLine < mLines.size() )
            {
                const std::string& s = mLines[ mLine ];
                std::size_t b = s.find_first_not_of( " \t\r", mPos );
                std::size_t e = s.find_last_not_of( " \t\r" );
                mLine++;
                mPos = 0;
                if( b != std::string::npos ) return s.substr( b, e - b + 1 );
            }
            throw std::invalid_argument( mFileName + ", end of file: " + Name + " is missing" );
        }

      private:

        static bool Is_Blank( char c ) { return std::isspace( static_cast< unsigned char >( c ) ) != 0; }

        std::string Next_Token()
        {
            const std::string& s = mLines[ mLine ];
            std::size_t b = mPos;
            while( mPos < s.size() && !Is_Blank( s[ mPos ] ) ) mPos++;
            return s.substr( b, mPos - b );
        }

        std::string                mFileName;
        std::vector< std::string > mLines;
        std::size_t                mLine;   // 0-based index of the current line
        std::size_t                mPos;    // position in the current line
    };
}

#endif
