#include "Offline/DbTables/inc/DbUtil.hh"
#include "Offline/DbTables/inc/DbIoV.hh"
#include "Offline/DbTables/inc/DbTableFactory.hh"
#include "cetlib_except/exception.h"
#include "cetlib/sha1.h"
#include <algorithm>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/split.hpp>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

// ****************************************************************
//   read a set of calibration tables from a file
//   format:
// TABLE tableName
// row1_col1 , row1_col2
// row2_col1 , row2_col2
// which may be repeated for more tables
//   the table line may have IOV information (see wiki for formats):
// TABLE tablename start_run:start_sr-end_run:end_sr
// # can include comment lines with hash as first char
mu2e::DbTableCollection mu2e::DbUtil::readFile(std::string const& fn,
                                               bool saveCsv) {
  if (fn.empty()) {
    throw cet::exception("DBFILE_NO_FILE_NAME")
        << "DbUtil::read called with no file name\n";
  }
  std::ifstream myfile;
  myfile.open(fn);
  if (!myfile.is_open()) {
    throw cet::exception("DBFILE_OPEN_FAILED")
        << "DbUtil::read failed to open " << fn << "\n";
  }
  // Read the entire file buffer into the string
  std::string txt((std::istreambuf_iterator<char>(myfile)),
                  std::istreambuf_iterator<char>());
  myfile.close();

  return readString(txt);
}

// ****************************************************************
//   read a set of calibration tables from text string
mu2e::DbTableCollection mu2e::DbUtil::readString(std::string const& txt,
                                               bool saveCsv) {

  mu2e::DbTableCollection coll;
  std::vector<std::string> lines = splitCsvLines(txt);

  mu2e::DbTable::ptr_t current;
  mu2e::DbIoV iov;
  std::vector<mu2e::DbIoV> iovv;
  std::string csv;
  int ncom0 = -1, ncom = 0;
  for (auto& line : lines) {
    boost::trim(line);  // remove whitespace
    // line was blank or comment, skip to next
    if (line.empty() || line[0] == '#') continue;

    // if this line starts a new table
    if (line.substr(0, 5) == "TABLE") {
      // if there is a table currently being read in, then finish it.
      // first fill the table based on the csv string
      // then add it to the vector as a DbLiveTable
      if (current.get() != nullptr) {
        current->fill(csv, saveCsv);
        current->hashCsv();
        for (auto const& ii : iovv) {
          coll.emplace_back(ii, current, -1, -1);
        }
        iovv.clear();
      }

      // split the line into simple words
      std::vector<std::string> words;
      boost::split(words, line, boost::is_any_of(" \t"),
                   boost::token_compress_on);

      if (words.size() < 2) {
        throw cet::exception("DBFILE_NO_TABLE_NAME")
            << "DbUtil::read failed to find table name in:" << line << " \n";
      }

      // create the type of table indicated, in a shared_ptr
      current = mu2e::DbTableFactory::newTable(words[1]);
      csv.clear();
      ncom0 = -1;

      if (words.size() == 2) {  // no iov, assume IOV is all data
        iov.setMax();
        iovv.emplace_back(iov);
      } else {  // has iov run/subrun information
        for (size_t i = 2; i < words.size(); i++) {
          iov.setByString(words[i]);
          iovv.emplace_back(iov);
        }
      }

    } else {
      if (current.get() == nullptr) {  // first line was not a "TABLE" line
        throw cet::exception("DBFILE_BAD_FIRST_LINE")
            << "DbUtil:: First useable line of file was not TABLE : " << line
            << " \n";
      }
      // add the line to the table csv string
      csv.append(line);
      csv.append("\n");
      // check if all csv rows have the same number of fields
      ncom = splitCsv(line).size();
      if (ncom0 < 0) {
        ncom0 = ncom;
      } else {
        if (ncom != ncom0) {
          throw cet::exception("DBFILE_BAD_COMMA_COUNT")
              << "DbUtil::read counted inconsistent number of comma fields in "
                 "line: "
              << line << " \n";
        }
      }
    } // endif on TABLE check
  } // loop over lines

  // if there is a table currently being read in, then finish it.
  // first fill the table based on the csv string
  // then add it to the vector as a DbLiveTable
  if (current.get() != nullptr) {
    current->fill(csv, saveCsv);
    current->hashCsv();
    for (auto const& ii : iovv) {
      coll.emplace_back(ii, current, -1, -1);
    }
    iovv.clear();
  }

  return coll;
}

// ****************************************************************
// write a set of calibration tables to a file
// output will respect the input format for easy read-edit-commit
void mu2e::DbUtil::writeFile(std::string const& fn,
                             DbTableCollection const& coll) {
  if (fn.empty()) {
    throw cet::exception("DBFILE_NO_FILE_NAME")
        << "DbUtil::write called with no file name\n";
  }
  // silently succeed if nothing to write
  if (coll.empty()) return;

  std::ofstream myfile;
  myfile.open(fn);
  if (!myfile.is_open()) {
    throw cet::exception("DBFILE_OPEN_FAILED")
        << "DbUtil::write failed to open " << fn << "\n";
  }

  // will need some logic so in the case of one cid
  // being used in two iovs, we only write table content once,
  // and write both iovs on one line with the content
  std::vector<bool> dv(coll.size(), false);

  for (size_t i = 0; i < coll.size(); i++) {
    if (!dv[i]) {
      auto const& livet = coll[i];
      DbTable const& tt = livet.table();
      myfile << "TABLE " << tt.name();
      // iov's for all occurances of the i'th cid
      for (size_t j = i; j < coll.size(); j++) {
        auto const& livetj = coll[j];
        if (livetj.cid() == livet.cid()) {
          myfile << " " << livetj.iov().to_string(true);
          dv[j] = true;
        }
      }
      myfile << std::endl;
      // error if table has rows but no content
      // must allow for variable-length tables with no rows
      if (tt.nrow() > 0 && tt.csv().size() == 0) {
        throw cet::exception("DBWRITEFILE_NO_CONTENT")
            << "DbUtil::writeFile no content in table " << tt.name()
            << " with cid " << livet.cid() << "\n";
      }
      myfile << tt.csv();
    }
  }
  myfile.close();
}

// ****************************************************************
// split a big string by its newlines
// the database csv should have a newline at the end of the last line
std::vector<std::string> mu2e::DbUtil::splitCsvLines(const std::string& csv) {
  std::vector<std::string> lines;
  bool in_quotes{false};
  std::string current_line;
  for (char c : csv) {
    if (c == '"') {
        in_quotes = !in_quotes;
        current_line += c;
    } else if (c == '\n' && !in_quotes) {
        lines.push_back(current_line);
        current_line.clear();
    } else {
        current_line += c;
    }
  }
  if (!current_line.empty()) {  // the last \n leads to a blank line at the end
    throw cet::exception("DBUTIL_NO_TERMINAL_NEWLINE")
        << "DbUtil::splitCsvLines csv did not have terminal newline\n";
  }

  return lines;
}


// ****************************************************************
// split a line by csv rules, including quotes
// assumes comment lines have been removed
std::vector<std::string> mu2e::DbUtil::splitCsv(const std::string& line,
                                                bool qemode) {
  std::vector<std::string> columns;  // columns of a line of csv

  std::size_t i, j;
  i = j = 0;  // i=beginning of current column, j=current position in parse
  bool quote = false;        // deal with commas in quotes
  while (i < line.size()) {  // while not the end of the string
    if (line[j] == '"') {
      if (!quote) {
        quote = true;
        j++;
      } else {                                 // could be embedded quote
        if (!qemode && line[j - 1] == '\\') {  // has form \"
          j++;  // just continue, slash already processed
        } else if (j < line.size() - 1 && line[j + 1] == '"') {  // has form ""
          j = j + 2;  // just continue, skip second quote
        } else {      // must be end quote
          quote = false;
          j++;
        }
      }
    } else if (line[j] == ',') {  // commas separate the columns
      if (quote) {                // if the comma was in a quote, then skip it
        j++;
      } else {  // non-quoted comma, make new column
        columns.emplace_back(line.c_str() + i, j - i);
        j++;
        i = j;
      }
    } else {  // just a char in a column
      j++;
    }
    if (j == line.size()) {
      if (quote) {  // if still in quote, then error
        throw cet::exception("DBUTIL_OPEN_QUOTE")
            << "DbUtil::splitCsv open quotes at end of line:" + line + "\n";
      }
      columns.emplace_back(line.c_str() + i, j - i);  // get the last column
      i = j;
    }
  }

  // remove lead and trail whitespace.  By reference: this loop used to take
  // the column by value, so it trimmed a copy and threw it away, leaving the
  // columns untrimmed and copying every field for nothing.  No table content
  // in the conditions database has whitespace-padded fields, so making the
  // trim real is a no-op there; it only takes effect on hand-edited input.
  for (auto& c : columns) boost::trim(c);

  return columns;
}

// ****************************************************************
// prepare a line of csv for an SQL insert command
// check special characters and add single quotes around every item
std::string mu2e::DbUtil::sqlLine(std::string const& line) {
  auto columns = DbUtil::splitCsv(line);
  std::string clean;
  for (auto cc : columns) {
    // if it is quoted, switch to single quotes
    // it should be trimmed of whitespace
    if (cc.front() == '"' && cc.back() == '"') {
      cc.front() = '\'';
      cc.back() = '\'';
    } else {
      // put it in single quotes
      cc = "'" + cc + "'";
    }
    // if there is a '""' or '\"', change them to '"'
    // if there is a ', change it to ''
    auto it = cc.begin();
    it++;  // skip first quote
    while (it != (cc.end() - 1)) {
      if ((*it) == '\\' && (*(it + 1)) == '"') {
        cc.erase(it);
      }
      if ((*it) == '"' && (*(it + 1)) == '"') {
        cc.erase(it);
      }
      if ((*it) == '\'') {
        cc.insert(it, '\'');
        it++;
      }
      it++;
    }
    clean.append(cc + ",");
  }
  clean.pop_back();  // remove last comma
  return clean;
}

// ****************************************************************
// return current local time as a formatted string
std::string mu2e::DbUtil::timeString() {
  time_t mtime;
  time(&mtime);
  struct tm* mtm = localtime(&mtime);
  std::ostringstream ss;
  ss << std::setfill('0') << std::setw(2) << mtm->tm_mon + 1 << "/"
     << std::setw(2) << mtm->tm_mday << "/" << std::setw(2)
     << mtm->tm_year % 100 << " " << std::setw(2) << mtm->tm_hour << ":"
     << std::setw(2) << mtm->tm_min << ":" << std::setw(2) << mtm->tm_sec;
  return ss.str();
}

// ****************************************************************
// Strip the query engine's CSV quoting from one field: trim it, remove one
// layer of surrounding double quotes, and collapse each doubled quote ("")
// back to a single one.
//
// Written as a single forward pass over the input with one allocation.  The
// obvious implementation -- std::string::replace in a find() loop -- is
// quadratic, because collapsing "" to " shrinks the string by a byte and so
// memmoves the entire remaining tail on every one of them.  That is not a
// theoretical concern: run 126311's TRK config is 7.3 MB holding 972,790
// doubled quotes (one per 7.5 bytes), which moved 3.6 TB and took 57 seconds
// on its own; the nine configs of that run took 75 s to unquote and 0.19 s to
// then parse as JSON.  The pass below does the same nine in 0.040 s.
std::string mu2e::DbUtil::simplfyQeString(std::string const& ss) {
  // trimmed bounds, [b,e] inclusive, found without copying the input
  constexpr const char* wspace = " \t\n\r";
  size_t b = ss.find_first_not_of(wspace);
  if (b == std::string::npos) return std::string();  // all whitespace
  size_t e = ss.find_last_not_of(wspace);
  if (e - b + 1 <= 1) return ss.substr(b, e - b + 1);

  // remove one layer of surrounding double quotes, then re-trim inside them
  if (ss[b] == '"' && ss[e] == '"') {
    ++b;
    --e;
    if (e + 1 <= b) return std::string();  // the quotes were the whole field
    size_t bb = ss.find_first_not_of(wspace, b);
    if (bb == std::string::npos || bb > e) return std::string();
    b = bb;
    e = ss.find_last_not_of(wspace, e);
  }

  // "" -> ", scanning left to right so pairs never overlap
  std::string out;
  out.reserve(e - b + 1);
  for (size_t i = b; i <= e; ++i) {
    out.push_back(ss[i]);
    if (ss[i] == '"' && i + 1 <= e && ss[i + 1] == '"') ++i;
  }
  return out;
}

// ****************************************************************
// return a hash of the csv of a table
std::string mu2e::DbUtil::hash(const std::string& csv) {
  std::string nominal;
  nominal.reserve(csv.size());
  std::vector<std::string> lines = mu2e::DbUtil::splitCsvLines(csv);
  for (auto const& line : lines) {
    bool qcontent = (!line.empty() && line[0]!='#');
    bool qtable = (line.size()>=5 && line.substr(0,5)=="TABLE");
    if(qcontent && ! qtable) {
      std::vector<std::string> words = splitCsv(line);
      for(auto const& word : words) {
        std::string temp = word;
        boost::trim(temp);
        if(temp.size()>1) {
          // in addition to removing surrounding whitespace, also remove
          // whitespace of quoted string since this happens on commit
          if(temp[0]=='"' && temp[temp.size()-1]=='"') {
            temp = temp.substr(1,temp.size()-2);
            boost::trim(temp);
          }
        }
        // add a comma to avoid rare ambiguity between columns
        nominal = nominal.append(temp+",");
      }
    }
  }
  auto sha1 = cet::sha1(nominal);
  auto digest = sha1.digest();
  std::stringstream ss;
  for (u_char byte : digest) {
    // Force each byte to print as a 2-digit lowercase hexadecimal value
    ss << std::hex << std::setw(2) << std::setfill('0')
       << static_cast<int>(byte);
  }
  return ss.str().substr(0,16);
}
