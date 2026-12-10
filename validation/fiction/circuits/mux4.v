module top( s0 , s1 , d0 , d1 , d2 , d3 , y );
  input s0 , s1 , d0 , d1 , d2 , d3 ;
  output y ;
  wire n1 , n2 , n3 , n4 , n5 , n6 , n7 , n8 , n9 , n10 , n11 , n12 , n13 ;
  assign n1 = ~s0 ;
  assign n2 = ~s1 ;
  assign n3 = n2 & n1 ;
  assign n4 = n3 & d0 ;
  assign n5 = n2 & s0 ;
  assign n6 = n5 & d1 ;
  assign n7 = s1 & n1 ;
  assign n8 = n7 & d2 ;
  assign n9 = s1 & s0 ;
  assign n10 = n9 & d3 ;
  assign n11 = n4 | n6 ;
  assign n12 = n8 | n10 ;
  assign n13 = n11 | n12 ;
  assign y = n13 ;
endmodule
